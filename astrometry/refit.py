"""Replay the local affine registration and test parallax sensitivity offline."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from astropy.wcs import WCS
from astropy.io import fits

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "evidence" / "pixels"
sys.path.insert(0, str(HERE))
import replay as rp

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--output",
    type=Path,
    help="Write new tables here instead of checking the saved tables",
)
args = parser.parse_args()


def read(path):
    with (BASE / path).open() as f:
        return list(csv.DictReader(f))


rows = read(HERE / "positions.csv")
pixels = read("xy/distortion/rectified.csv")
data = {
    str(r["exposure"]): r
    for fn in ("additional", "calibration")
    for r in json.loads((BASE / (fn + ".json")).read_text())
}


def cols(*keys):
    return np.array([[float(r[k]) for k in keys] for r in rows])


old = cols("east_mas", "north_mas")
err = cols("sigma_east_mas", "sigma_north_mas")
mjd = cols("mjd_utc").ravel()
bands = np.array([r["band"] for r in rows])
dates = np.array([r["utc"][:10] for r in rows])
A = rp.design(mjd, bands, cols("parallax_east", "parallax_north"))


def weight(r):
    pool = np.array(r["synthetic_errors_mas"])
    scatter = 1.4826 * np.median(abs(pool - np.median(pool, axis=0)), axis=0)
    return np.maximum(r["formal_mas"], scatter) ** -2


tan = WCS(naxis=2)
tan.wcs.crval = rp.ORIGIN
tan.wcs.ctype = ["RA---TAN", "DEC--TAN"]
tan.wcs.crpix = [0, 0]
tan.wcs.cdelt = [1 / 3600000] * 2
cat = {r["source"]: r for r in read("xy/references.csv")}
diag = {
    r["exposure"]: float(r["target_affine_vs_shift_mas"])
    for r in read("xy/distortion/diagnostics.csv")
}


def sky_at(s, t, earth):
    r = cat[s]
    ra, dec, epoch, ma, md, plx = [
        float(r[k])
        for k in "ra_deg dec_deg ref_epoch_jyear pmra_masyr pmdec_masyr parallax_mas".split()
    ]
    a, d = np.deg2rad([ra, dec])
    sa, sd = np.sin([a, d])
    ca, cd = np.cos([a, d])
    shift = (
        np.array([ma, md]) * (t.jyear - epoch)
        - plx * np.array([[-sa, ca, 0], [-ca * sd, -sa * sd, cd]]) @ earth
    )
    return [ra, dec] + shift / [cd, 1] / 3600000


truth = {}
for e, v in data.items():
    t = rp.Time(v["mjd"], format="mjd")
    earth = rp.get_body_barycentric("earth", t).xyz.to_value("au")
    truth[e] = {r["id"]: sky_at(r["id"], t, earth) for r in v["reference"]["controls"]}
sets = []
for i, r in enumerate(rows):
    ids = r["archive_ids"].split()
    positions = np.array([data[e]["target_xy_mas"] for e in ids])
    weights = np.ones_like(positions)
    if len(ids) == 4:
        weights = np.array([weight(data[e]) for e in ids])
    if len(ids) == 2:
        # The two J images use the formal per-axis centroid variances.
        weights = np.array([data[e]["formal_mas"] for e in ids]) ** -2
    np.testing.assert_allclose(
        np.average(positions, axis=0, weights=weights), old[i], rtol=0, atol=0.001
    )
    sets.append((ids, weights))


def corrected(exclude=None, equal=False):
    out = []
    for ids, weights in sets:
        values = []
        for e in ids:
            refs = truth[e]
            xy = {
                p["source"]: np.array([float(p[k]) for k in ("x_rect", "y_rect")])
                for p in pixels
                if p["exposure"] == e
            }
            keys = [s for s in refs if s != exclude]
            x = np.array([xy[s] - xy["target"] for s in keys])
            y = tan.all_world2pix([refs[s] for s in keys], 1)
            # Center the plate on the target. Its sky coordinates are the intercept.
            coeff, _, rank, _ = np.linalg.lstsq(
                np.column_stack([x, np.ones(len(x))]), y, rcond=None
            )
            assert rank == 3
            if exclude is None:
                w = WCS(fits.Header.fromtextfile(BASE / "xy/wcs" / (e + ".hdr")))
                raw = {
                    p["source"]: [float(p["x"]), float(p["y"])]
                    for p in pixels
                    if p["exposure"] == e
                }
                sky = tan.all_world2pix(
                    w.all_pix2world([raw[k] for k in keys + ["target"]], 1), 1
                )
                median = sky[-1] + np.median(y - sky[:-1], axis=0)
                np.testing.assert_allclose(
                    np.linalg.norm(coeff[-1] - median), diag[e], atol=0.001
                )
            values.append(
                (tan.all_pix2world([coeff[-1]], 1)[0] - rp.ORIGIN) * rp.MAS_PER_DEG
            )
        out.append(np.average(values, axis=0, weights=None if equal else weights))
    return np.array(out)


def solve(pos, keep=None, reg=True):
    if keep is None:
        keep = np.ones(len(rows), bool)
    k = np.repeat(keep, 2)
    a = A[k]
    if not reg:
        a = a[:, np.any(a != 0, axis=0)]
    v, c = rp.fit(a, pos[keep].ravel(), err[keep].ravel(), reg)
    return np.array(
        [
            v[-1],
            np.sqrt(c[-1, -1]),
            np.sum(((a @ v - pos[keep].ravel()) / err[keep].ravel()) ** 2),
        ]
    )


new = corrected()
raw = dates == "2013-09-19"
vista = bands == "J"
des = ~(raw | vista)
results = []


def record(test, pos, keep=None):
    result = {"test": test}
    for model, regularize in [("gaussian", True), ("free", False)]:
        plx, sigma, chi = solve(pos, keep, regularize)
        result[model + "_mas"] = round(plx, 5)
        result[model + "_sigma_mas"] = round(sigma, 5)
        result[model + "_data_chi2"] = round(chi, 5)
    results.append(result)


record("original", old)
record("rectified", new)
record("without engineering", new, ~raw)
record("DES only", new, des)
for group, mask in [("DES", des), ("VISTA", vista), ("engineering", raw)]:
    record("change only " + group, np.where(mask[:, None], new, old))
record("equal weights within combined epochs", corrected(equal=True))
for date in sorted(set(dates)):
    record("omit night " + date, new, dates != date)
for source in sorted(cat):
    record("omit star " + source, corrected(source))

positions = [
    dict(r, east_mas=e, north_mas=n) for r, (e, n) in zip(rows, new, strict=True)
]


def table(filename, records, numeric):
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        with (args.output / filename).open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
        return
    for saved, actual in zip(read(HERE / filename), records, strict=True):
        for key, value in actual.items():
            if key in numeric:
                np.testing.assert_allclose(
                    float(saved[key]),
                    value,
                    atol=0.002,
                    rtol=0,
                    err_msg=filename + " " + key,
                )
            elif saved[key] != value:
                raise ValueError(f"{filename} mismatch for {key}")


table("corrected_positions.csv", positions, {"east_mas", "north_mas"})
table("sensitivity.csv", results, set(results[0]) - {"test"})
for r in results[:4]:
    print(
        f"{r['test']}: {r['gaussian_mas']:.2f} +/- {r['gaussian_sigma_mas']:.2f} mas, free {r['free_mas']:.2f} +/- {r['free_sigma_mas']:.2f} mas"
    )
print(f"{len(positions)} positions, {len(results)} pairs of fits")
