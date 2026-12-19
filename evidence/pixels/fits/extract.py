"""Build one source list per archived detector image from verified inputs."""

import argparse
import csv
import hashlib
import re
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import native as n

XY = HERE.parent / "xy"
TARGET = "CWISE J012845.26-450548.0"
ANCHORS = {"z": "256709", "Y": "255551", "J": "5440548"}
# One-based columns with repeated peaks and anomalous pixel distributions.
STRIPES = {"470209": 300, "495008": 300, "255551": 90, "256709": 90}


def read(file):
    with (XY / file).open() as f:
        return list(csv.DictReader(f))


def offsets(sky, center):
    return (sky - center) * [3600 * np.cos(np.deg2rad(center[1])), 3600]


def usable(p, bounds):
    x0, y0, x1, y1 = bounds
    return (
        (p[..., 0] >= x0 + 7)
        & (p[..., 0] <= x1 - 7)
        & (p[..., 1] >= y0 + 7)
        & (p[..., 1] <= y1 - 7)
    )


def field(w, center, bounds):
    # One sample per square arcsecond, at cell centers.
    grid = np.arange(300) - 149.5
    sky = center + np.stack(np.meshgrid(grid, grid), axis=-1).reshape(-1, 2) / [
        3600 * np.cos(np.deg2rad(center[1])),
        3600,
    ]
    px = w.all_world2pix(sky, 1)
    return px.min(axis=0), px.max(axis=0), float(usable(px, bounds).mean())


def profile(image, seed, width, prior=None):
    box = n.stamp(image, seed - 1, 7)
    if box is None:
        return None
    if prior is None:
        fit = n.fit(box, width)
        if fit is None or fit["free_snr"] < 5 or np.max(abs(fit["dxdy"])) >= 2.49:
            return None
        xy = seed + fit["dxdy"]
        err = fit["sigma"]
        snr = fit["free_snr"]
    else:
        xy = seed
        err = [float(prior[k]) for k in ("sigma_x", "sigma_y")]
        snr = float(prior["snr_fit"])
    if not np.all(np.isfinite([*err, snr])) or min(err) <= 0:
        return None
    x, y, z = [v.ravel() for v in box]
    dx, dy = xy - seed
    psf = np.exp(-0.5 * (((x - dx) / width[0]) ** 2 + ((y - dy) / width[1]) ** 2))
    design = np.column_stack([psf, np.ones(len(z)), x, y])
    coeff = np.linalg.lstsq(design, z, rcond=None)[0]
    flux = coeff[0] * 2 * np.pi * np.prod(width)
    if not np.isfinite(flux) or flux <= 0:
        return None
    # Shape diagnostic, not a formal chi-square or classification.
    sky = z[np.hypot(x, y) > 3.3 * max(width)]
    scatter = n.robust(sky)
    if not scatter > 0:
        return None
    residual = np.sqrt(np.mean((z - design @ coeff) ** 2)) / scatter
    return (*xy, *err, flux, snr, prior is not None, residual, z.max())


def measure(r, target, images):
    e = r["exposure"]
    path = images / r["file"]
    if hashlib.sha256(path.read_bytes()).hexdigest() != r["sha256"]:
        raise ValueError(f"Source hash mismatch for {e}")
    w = WCS(fits.Header.fromtextfile(XY / "wcs" / (e + ".hdr")))
    with fits.open(path, memmap=False) as hd:
        h = next(h for h in hd if h.data is not None and h.data.ndim == 2)
        image = h.data
        height, length = image.shape
        assert (length, height) == (int(r["nx"]), int(r["ny"]))
        header = h.header
        time = float(header.get("EXPTIME", hd[0].header.get("EXPTIME")))
        bounds = (1, 1, length, height)
        if r["kind"] == "DECam_raw":
            x0, x1, y0, y1 = map(int, re.findall(r"\d+", header["DATASEC"]))
            bounds = (x0, y0, x1, y1)
        width = np.array([float(r["psf_sigma_x"]), float(r["psf_sigma_y"])])
        pos = np.array([float(target[k]) for k in ("x", "y")])
        center = w.all_pix2world([pos], 1)[0]
        lower, upper, coverage = field(w, center, bounds)
        # Detect on a padded region. Clip final centroids in sky coordinates.
        start = np.maximum(np.floor(lower).astype(int) - 18, np.array(bounds[:2]) - 1)
        end = np.minimum(np.ceil(upper).astype(int) + 18, bounds[2:])
        x0, y0 = start
        a = image[y0 : end[1], x0 : end[0]].astype(float)
        a[~np.isfinite(a)] = np.nanmedian(a)
        smooth = gaussian_filter(a, width[::-1])
        # Remove broad spatial gradients before locating local maxima.
        high = smooth - gaussian_filter(a, 12)
        threshold = np.median(high) + 3.5 * n.robust(high.ravel())
        yy, xx = np.nonzero((high == maximum_filter(high, 5)) & (high > threshold))
        seeds = np.c_[xx, yy] + start + 1
        seeds = seeds[usable(seeds, bounds)]
        records = [profile(image, pos, width, target)]
        if records[0] is None:
            raise ValueError(e)
        for seed in seeds:
            if e in STRIPES and abs(seed[0] - STRIPES[e]) <= 2:
                continue
            model = profile(image, seed, width)
            if model is None or not usable(np.asarray(model[:2]), bounds):
                continue
            if e in STRIPES and abs(model[0] - STRIPES[e]) <= 2:
                continue
            records.append(model)
        tab = Table(
            rows=records, names="x y errx erry flux snr is_target fit_rms peak".split()
        )
        sky = w.all_pix2world(np.c_[tab["x"], tab["y"]], 1)
        tab["ra"], tab["dec"] = sky.T
        tab = tab[np.all(abs(offsets(sky, center)) <= 150, axis=1)]
        # Protect the original target row when the source finder also detects it.
        points = np.c_[tab["x"], tab["y"]]
        tree = cKDTree(points)
        rejected = set()
        keep = []
        for i in np.argsort(-np.where(tab["is_target"], np.inf, tab["snr"])):
            if i in rejected:
                continue
            keep.append(i)
            rejected.update(tree.query_ball_point(points[i], 2.5))
        tab = tab[keep]
        tab["id"] = np.arange(1, len(tab) + 1, dtype=np.int32)
        tab["mag"] = -2.5 * np.log10(tab["flux"])
        # Keep dubious sources available, but flag them before calibration.
        points = points[keep]
        dist = cKDTree(points).query(points, k=2)[0][:, 1]
        sat = float(header.get("SATURATE", hd[0].header.get("SATURATE", np.inf)))
        flags = np.zeros(len(tab), dtype=np.int32)
        flags[tab["fit_rms"] > 5] |= 1
        flags[dist < 3 * max(width)] |= 2
        flags[tab["peak"] >= sat] |= 4
        flags[
            ~usable(
                points, (bounds[0] + 8, bounds[1] + 8, bounds[2] - 8, bounds[3] - 8)
            )
        ] |= 8
        if e in STRIPES:
            flags[abs(tab["x"] - STRIPES[e]) <= 8] |= 16
        if r["target_pass"] != "True":
            flags[tab["is_target"]] |= 32
        tab["flags"] = flags
        # Link only the Gaia stars already measured independently on this frame.
        tab["gaia_id"] = np.full(len(tab), "", dtype="U20")
        for star in read("centroids.csv"):
            if star["exposure"] != e or star["role"] != "reference":
                continue
            diff = np.linalg.norm(points - [float(star["x"]), float(star["y"])], axis=1)
            if min(diff) < 0.15:
                tab["gaia_id"][np.argmin(diff)] = star["source"]
        hdr = {
            "OBJECT": TARGET,
            "MJD": float(r["mjd_utc"]),
            "MJD-OBS": float(r["mjd_utc"]),
            "TIMESYS": "UTC",
            "TARRA": center[0],
            "TARDEC": center[1],
            "FILTER": r["band"],
            "EXPOSURE": e,
            "DETECTOR": r["detector"],
            "PROGRAM": r["program"],
            "KIND": r["kind"],
            "EXPTIME": time,
            "BOXSIZE": 300.0,
            "COVERAGE": round(coverage, 5),
            "SNRMIN": 5.0,
            "TARPASS": r["target_pass"] == "True",
            "PIXSCALE": float(3600 * np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))),
            "SRCFILE": r["file"],
            "SHA256": r["sha256"],
            "STRIPE": STRIPES.get(e, 0),
        }
        if np.isfinite(sat):
            hdr["SATURATE"] = sat
        if e == ANCHORS[r["band"]]:
            hdr["MAGZP"] = float(
                header["MAGZPT"] + 2.5 * np.log10(time)
                if r["band"] == "J"
                else header.get("MAGZERO1", hd[0].header.get("MAGZERO1"))
            )
    return tab, hdr


def calibrate(tab, hdr, ref, anchor):
    def bright(t):
        t = t[(t["snr"] > 20) & (~t["is_target"]) & (t["flags"] == 0)]
        return offsets(
            np.c_[t["ra"], t["dec"]], [anchor["TARRA"], anchor["TARDEC"]]
        ), np.asarray(t["mag"])

    a, ma = bright(tab)
    b, mb = bright(ref)
    dist, j = cKDTree(b).query(a)
    back = cKDTree(a).query(b)[1]
    ok = (dist < 1.5) & (back[j] == np.arange(len(a)))
    dm = mb[j[ok]] - ma[ok]
    if len(dm):
        dm = dm[abs(dm - np.median(dm)) <= max(0.1, 3 * n.robust(dm))]
    hdr["NZP"] = len(dm)
    if hdr["EXPOSURE"] == anchor["EXPOSURE"]:
        hdr["MAGREF"] = "HEADER"
    elif len(dm) >= 3:
        hdr["MAGZP"] = float(anchor["MAGZP"] + np.median(dm))
        hdr["MAGREF"] = anchor["EXPOSURE"]
        hdr["ZPSCAT"] = float(n.robust(dm))
    else:
        hdr["MAGZP"] = 25.0
        hdr["MAGREF"] = "INSTR"


def save(tab, hdr, out):
    tab["mag"] += hdr["MAGZP"]
    hdr["TARROW"] = 1
    for k in ["x", "y", "errx", "erry"]:
        tab[k].unit = "pix"
    for k in ["ra", "dec"]:
        tab[k].unit = "deg"
    tab["mag"].unit = "mag"
    tab["flux"].unit = "count"
    data = fits.BinTableHDU(
        tab[
            "id x y errx erry ra dec mag flux snr is_target fit_rms flags gaia_id".split()
        ],
        name="OBJECTS",
    )
    primary = fits.PrimaryHDU()
    for hdu in (primary, data):
        hdu.header.update(hdr)
    data.header.update(
        fits.Header.fromtextfile(XY / "wcs" / (hdr["EXPOSURE"] + ".hdr"))
    )
    camera = "VISTA" if hdr["KIND"].startswith("VISTA") else "DECam"
    file = f"CWISE_J012845_{camera}_{hdr['EXPOSURE']}_{hdr['DETECTOR']}_{hdr['FILTER']}.fits"
    folder = out if hdr["TARPASS"] else out / "weak"
    folder.mkdir(parents=True, exist_ok=True)
    fits.HDUList([primary, data]).writeto(folder / file, overwrite=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("images", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    targets = {
        t["exposure"]: t for t in read("centroids.csv") if t["source"] == "target"
    }
    catalogs = {}
    for r in read("frames.csv"):
        e = r["exposure"]
        catalogs[e] = measure(r, targets[e], args.images)
        print(e, len(catalogs[e][0]), flush=True)
    for tab, hdr in catalogs.values():
        calibrate(tab, hdr, *catalogs[ANCHORS[hdr["FILTER"]]])
    for tab, hdr in catalogs.values():
        save(tab, hdr, args.output)
        print(
            hdr["EXPOSURE"],
            hdr["MAGREF"],
            hdr["NZP"],
            round(hdr["MAGZP"], 3),
            round(tab["mag"][0], 3),
            flush=True,
        )


if __name__ == "__main__":
    main()
