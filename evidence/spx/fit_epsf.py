"""Fit SPHEREx point sources with alternative backgrounds and catalog neighbors."""
import csv

from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_area
import numpy as np
from scipy.ndimage import map_coordinates

SOURCE_FLAG = 1 << 21
OFFSETS = [(0, 0)] + [(east, north) for east in (-24, 0, 24) for north in (-24, 0, 24)
                      if east or north]
OFFSETS.extend([(6, 0), (-6, 0), (0, 6), (0, -6)])
MODES = {"alone-plane": (False, True), "neighbors-plane": (True, True),
         "neighbors-constant": (True, False)}


def write_rows(path, rows):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sky_position(ra, dec, east, north):
    return ra + east / (3600 * np.cos(np.deg2rad(dec))), dec + north / 3600


def years_from(epoch, mjd):
    return (mjd - epoch) / 365.25


def track_position(track, mjd):
    epoch, ra, dec, pmra, pmdec = track
    elapsed = years_from(epoch, mjd)
    return sky_position(ra, dec, pmra * elapsed, pmdec * elapsed)


def epsf_template(hdu, x, y, xx, yy, x_origin, y_origin):
    epsf = hdu.data
    zone = np.argmin((epsf["XCENTER"] - x - x_origin)**2 +
                     (epsf["YCENTER"] - y - y_origin)**2)
    model = epsf["EPSF"][zone]
    y_mid, x_mid = (np.array(model.shape) - 1) / 2
    x_sampling, y_sampling = hdu.header["OVSMPX"], hdu.header["OVSMPY"]

    def evaluate(x_grid, y_grid):
        return map_coordinates(model, [y_mid + (y_grid - y) * y_sampling,
                                       x_mid + (x_grid - x) * x_sampling],
                               order=3, mode="constant", cval=0)

    y_grid, x_grid = np.mgrid[round(y)-5:round(y)+6, round(x)-5:round(x)+6]
    normalization = evaluate(x_grid, y_grid).sum()
    return evaluate(xx, yy) / normalization, zone


def solve(image, variance, valid, xx, yy, target_psf, neighbors, center, plane, unit):
    x, y = center
    radius = np.hypot(xx - x, yy - y)
    use = valid & (radius <= 4.75)
    pixel_count = int(use.sum())
    if pixel_count < 32 or not use[round(y), round(x)]:
        return None
    design = [target_psf[use], np.ones(pixel_count)]
    if plane:
        design.extend(((xx[use] - x) / 4.75, (yy[use] - y) / 4.75))
    included = []
    for name, xp, yp, profile in neighbors:
        if 0.5 <= np.hypot(x - xp, y - yp) and np.sum(profile[use]) >= 0.15:
            design.append(profile[use])
            included.append(name)
    weights = 1 / np.sqrt(variance[use])
    weighted = np.column_stack(design) * weights[:, None]
    data = image[use] * weights
    estimate, _, rank, _ = np.linalg.lstsq(weighted, data, rcond=None)
    if rank != len(design):
        return None
    covariance = np.linalg.inv(weighted.T @ weighted)
    residual = weighted @ estimate - data
    reduced_chi2 = float(residual @ residual / (pixel_count - rank))
    return (float(estimate[0] * unit), float(np.sqrt(covariance[0, 0]) * unit),
            reduced_chi2, pixel_count, "|".join(included))


def fit_cutout(path, track, neighbors, detectors=(6,)):
    with fits.open(path) as product:
        image_hdu = product["IMAGE"]
        header = image_hdu.header
        if header["DETECTOR"] not in detectors:
            return
        image = image_hdu.data.astype(float)
        variance = product["VARIANCE"].data.astype(float)
        flags = product["FLAGS"].data
        valid = (np.isfinite(image) & np.isfinite(variance) & (variance > 0) & ((flags & ~SOURCE_FLAG) == 0))
        y_origin, x_origin = (1 - header[key] for key in ("CRPIX2A", "CRPIX1A"))
        image_wcs = WCS(header)
        wavelength_header = header.copy()
        for keyword in ("A_ORDER", "B_ORDER", "AP_ORDER", "BP_ORDER"):
            wavelength_header.remove(keyword, ignore_missing=True)
        wave_wcs = WCS(wavelength_header, key="W", fobj=product)
        mjd = header["MJD-AVG"]
        ra, dec = track_position(track, mjd)
        yy, xx = np.indices(image.shape)
        sb_to_ujy = 1e12 * proj_plane_pixel_area(image_wcs) * (np.pi / 180)**2
        models = []
        for name, neighbor, _ in neighbors:
            xp, yp = map(float, image_wcs.world_to_pixel_values(*track_position(neighbor, mjd)))
            if -2 <= xp < image.shape[1] + 2 and -2 <= yp < image.shape[0] + 2:
                psf, _ = epsf_template(product["EPSF"], xp, yp, xx, yy, x_origin, y_origin)
                models.append((name, xp, yp, psf))
        for east, north in OFFSETS:
            x, y = map(float, image_wcs.world_to_pixel_values(*sky_position(ra, dec, east, north)))
            if not (1 <= x < image.shape[1] - 1 and 1 <= y < image.shape[0] - 1):
                continue
            psf, zone = epsf_template(product["EPSF"], x, y, xx, yy, x_origin, y_origin)
            wavelength, bandwidth = wave_wcs.wcs_pix2world([[x, y]], 0)[0]
            for mode, (deblend, plane) in MODES.items():
                fit = solve(image, variance, valid, xx, yy, psf, models if deblend else [],
                            (x, y), plane, sb_to_ujy)
                if fit is None:
                    continue
                flux, error, chi2, pixels, included = fit
                yield dict(filename=path.name, mjd=round(mjd, 8), mode=mode,
                           east_arcsec=east, north_arcsec=north, wavelength_um=round(float(wavelength), 6),
                           bandwidth_um=round(float(bandwidth), 6), epsf_zone=int(zone),
                           good_pixels=pixels, flux_ujy=round(flux, 5), error_ujy=round(error, 5),
                           reduced_chi2=round(chi2, 4), neighbors=included)
