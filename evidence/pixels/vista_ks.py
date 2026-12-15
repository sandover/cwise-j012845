"""Test both 2009 VISTA Ks pawprints at the independent J position."""
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys
import warnings

from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS
import numpy as np

HERE = Path(__file__).resolve().parent.parent / "infrared"
from native import ARCSEC, VISTA_REF, fit, register, stamp


def scene(path, url, pawprint, gaia):
    calibration_path = HERE / "vista-ks-calibrators.csv"
    with warnings.catch_warnings(), fits.open(path) as hdus:
        warnings.simplefilter("ignore", FITSFixedWarning)
        hdu = next(h for h in hdus if h.data is not None and h.data.ndim == 2)
        data, hdr = hdu.data, hdu.header
        wcs = WCS(hdr).celestial
        mjd = hdr["MJD-OBS"]
        sigma = hdr["SEEING"] / 2.35482
        width = [sigma, sigma]
        raw = wcs.world_to_pixel_values(*VISTA_REF)
        samples = []
        for x in np.arange(-110, 111, 11):
            for y in np.arange(-110, 111, 11):
                if max(abs(x), abs(y)) < 22:
                    continue
                samples.append((x, y))
        standards = []
        with calibration_path.open() as handle:
            for r in csv.DictReader(handle):
                position = wcs.world_to_pixel_values(float(r["ra"]), float(r["dec"]))
                control = fit(stamp(data, position, 7), width)
                if control is not None and control["free_snr"] > 20:
                    label = float(r["aperMag3"])
                    standards.append(dict(ra_deg=float(r["ra"]), dec_deg=float(r["dec"]), ks_catalog_vega=label,
                                          signal=control["height"], zero_point=label + 2.5 * np.log10(control["height"]),
                                          dxdy_px=control["dxdy"].tolist()))
        registration = register(data, wcs, VISTA_REF, gaia, mjd, width, "VISTA")
        if registration is None:
            dxdy = np.median([r["dxdy_px"] for r in standards], axis=0)
            xy = raw + dxdy
            sky_shift = wcs.pixel_to_world_values(*xy) - VISTA_REF
        else:
            sky_shift = np.asarray(registration["median"]) / (ARCSEC * 1000)
            xy = np.asarray(wcs.world_to_pixel_values(*(VISTA_REF + sky_shift)))
        target = fit(stamp(data, xy, 7), width)
        result_sky = wcs.pixel_to_world_values(*(xy + target["dxdy"])) - sky_shift
        background = [model["snr"] for offset in samples if (model := fit(stamp(data, xy + offset, 7), width))]
        middle = np.median(background)
        noise = 1.4826 * np.median(abs(np.asarray(background) - middle))
        zeros = np.array([r["zero_point"] for r in standards])
        zero = np.median(zeros)
        scatter = 1.4826 * np.median(abs(zeros - zero))
        forced_height = target["height"] * target["snr"] / target["free_snr"]
        forced_local = (target["snr"] - middle) / noise
        magnitude = zero - 2.5 * np.log10(forced_height)
        magnitude_error = np.hypot(2.5 / np.log(10) / forced_local, scatter)
        fit_result = {k: np.asarray(v).tolist() for k, v in target.items()}
        result = dict(path=path.name, archive_url=url,
                      sha256=sha256(path.read_bytes()).hexdigest(), pawprint_id=pawprint,
                      raw_exposure=hdus[0].header.get("ARCFILE"), mjd_obs=mjd, fwhm_px=hdr["SEEING"],
                      frozen_j_position_deg=VISTA_REF.tolist(), gaia_registration=registration,
                      raw_wcs_pixel=list(map(float, raw)), registered_pixel=list(map(float, xy)),
                      free_centroid_deg=result_sky.tolist(), fit=fit_result, empirical_control_count=len(background),
                      forced_local_sigma=float(forced_local),
                      local_control_counts_ge=sum(np.asarray(background) >= target["snr"]).item(),
                      offset_arcsec=((result_sky - VISTA_REF) * ARCSEC).tolist(),
                      photometric_controls=standards, local_zeropoint_scatter_mag=float(scatter),
                      ks_vega=float(magnitude), ks_error_mag=float(magnitude_error))
    return result


if __name__ == "__main__":
    cache = Path(sys.argv[1])
    gaia = json.loads(Path(__file__).with_name("gaia.json").read_text())
    first = cache / "ks-09:46:57.310.fits"
    second = cache / "vsa-ks-5440422.fits.gz"
    products = [
        (first, "https://dataportal.eso.org/dataPortal/soda/sync?ID=ivo%3A%2F%2Feso.org%2FID%3FADP.2014-10-13T09%3A46%3A57.310&CIRCLE=22.18749+-45.09674+0.035", 5440398),
        (second, (Path(__file__).with_name("vsa-ks.txt")).read_text().strip(), 5440422),
    ]
    for path, url, pawprint in products:
        result = scene(path, url, pawprint, gaia)
        output = "vista-ks.json" if pawprint == 5440422 else "vista-ks-first.json"
        (HERE / output).write_text(json.dumps(result, indent=2) + "\n")
        print(pawprint, "forced", result["forced_local_sigma"], "free", result["fit"]["free_snr"],
              "offset arcsec", result["offset_arcsec"], "Ks", result["ks_vega"], "+/-", result["ks_error_mag"])
