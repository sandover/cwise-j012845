"""Where does the near-infrared T-like signal peak on SPHEREx detectors?"""

import sys, json, warnings
from pathlib import Path
import numpy as np
from scipy.ndimage import map_coordinates, spline_filter
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from astropy.wcs.utils import proj_plane_pixel_area

from extract import field, track
from fit_epsf import epsf_template, track_position as neighbor_position, SOURCE_FLAG

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import compare as c

warnings.simplefilter("ignore", FITSFixedWarning)
files = {p.name: p for arg in sys.argv[3:5] for p in Path(arg).glob("*.fits")}
q = json.load(open("results.json"))["neighbors-plane-masked"]["all"]["best"]["T"]


def keep(r):
    w = float(r["wavelength_um"])
    return (
        r["mode"] == "neighbors-plane"
        and r["east_arcsec"] == r["north_arcsec"] == "0"
        and 0.95 <= w <= 2.35
        and not (1.35 <= w <= 1.45 or 1.8 <= w <= 1.95)
    )


rows = [r for r in c.old + c.new if keep(r)]
a, x, y, e = c.sample(rows)
flux = a[:, q["k"]] * q["amplitude"]
assert np.allclose(x, [float(r["wavelength_um"]) for r in rows])
pm = np.array(track[3:])
grid = np.array([[i, j] for j in range(-6, 7) for i in range(-6, 7)])
out = []
for r, f in zip(rows, flux):
    with fits.open(files[r["filename"]]) as p:
        h = p["IMAGE"].header
        w = WCS(h)
        t = h["MJD-AVG"]
        ra, dec = neighbor_position(track, t)
        v = (t - 57170) / 365.25 * pm
        offsets = np.vstack(([0, 0], -v, -2 * v, (55177 - t) / 365.25 * pm, grid))
        sky = [ra, dec] + offsets / [3600 * np.cos(np.deg2rad(dec)), 3600]
        xy = w.all_world2pix(sky, 0)
        x0, y0 = xy[0]
        image = p["IMAGE"].data.astype(float)
        var = p["VARIANCE"].data.astype(float)
        yy, xx = np.indices(image.shape)
        valid = (
            np.isfinite(image)
            & np.isfinite(var)
            & (var > 0)
            & ((p["FLAGS"].data & ~SOURCE_FLAG) == 0)
            & (np.hypot(xx - x0, yy - y0) <= 4.75)
        )
        weight = 1 / np.sqrt(var[valid])
        unit = 1e12 * proj_plane_pixel_area(w) * (np.pi / 180) ** 2
        xo, yo = 1 - h["CRPIX1A"], 1 - h["CRPIX2A"]
        base = [np.ones(valid.sum()), xx[valid] - x0, yy[valid] - y0]
        for name, other, _ in field:
            u, v = map(float, w.world_to_pixel_values(*neighbor_position(other, t)))
            if (
                -2 <= u < image.shape[1] + 2
                and -2 <= v < image.shape[0] + 2
                and np.hypot(u - x0, v - y0) >= 0.5
            ):
                psf, _ = epsf_template(p["EPSF"], u, v, xx, yy, xo, yo)
                if psf[valid].sum() >= 0.15:
                    base.append(psf[valid])
        basis = np.linalg.qr(np.column_stack(base) * weight[:, None])[0]
        data = image[valid] * weight
        data -= basis @ (basis.T @ data)
        epsf = p["EPSF"]
        model = epsf.data["EPSF"][int(r["epsf_zone"])]
        my, mx = (np.array(model.shape) - 1) / 2
        sx, sy = epsf.header["OVSMPX"], epsf.header["OVSMPY"]
        coeff = spline_filter(model)
        xp, yp = xy.T[:, :, None]

        def light(xs, ys):
            return map_coordinates(
                coeff,
                [my + (ys - yp) * sy, mx + (xs - xp) * sx],
                order=3,
                prefilter=False,
            )

        ny, nx = np.mgrid[-5:6, -5:6]
        norm = light(np.rint(xp) + nx.ravel(), np.rint(yp) + ny.ravel()).sum(axis=1)
        psf = light(xx[valid], yy[valid]) / norm[:, None] * weight * f / unit
        psf -= (psf @ basis) @ basis.T
        dot = psf @ data
        power = (psf**2).sum(axis=1)
        assert abs(dot[0] * f / power[0] - float(r["flux_ujy"])) < 0.02
        out.append(
            dict(
                name=r["filename"],
                mjd=t,
                flux=f,
                dot=dot.tolist(),
                power=power.tolist(),
                cross=float(psf[0] @ psf[1]),
                central=(psf @ psf[0]).tolist(),
            )
        )


def solve(rows, flat=False):
    if flat:
        rows = [
            dict(
                dot=np.array(r["dot"]) * 40 / r["flux"],
                power=np.array(r["power"]) * (40 / r["flux"]) ** 2,
                cross=r["cross"] * (40 / r["flux"]) ** 2,
            )
            for r in rows
        ]
    b = np.sum([r["dot"] for r in rows], axis=0)
    d = np.sum([r["power"] for r in rows], axis=0)
    cross = sum(r["cross"] for r in rows)
    inv = np.linalg.inv([[d[0], cross], [cross, d[1]]])
    gain = np.maximum(0, b) ** 2 / d
    return dict(
        n=len(rows),
        gain=gain[:4].tolist(),
        relative_scale=(b[:4] / d[:4]).tolist(),
        joint=(inv @ b[:2]).tolist(),
        errors=np.sqrt(np.diag(inv)).tolist(),
        peak=grid[gain[4:].argmax()].tolist(),
        gain_grid=gain[4:].reshape(13, 13).tolist(),
    )


cuts = json.load(open("challenge.json"))["cuts"]
answer = [solve(out)] + [
    solve([r for r in out if np.searchsorted(cuts, r["mjd"]) == j]) for j in range(3)
]
for j, item in enumerate(answer):
    item["flat"] = solve(
        out if j == 0 else [r for r in out if np.searchsorted(cuts, r["mjd"]) == j - 1],
        True,
    )
    print(j, item["peak"], item["flat"]["peak"], item["flat"]["gain"])
Path("evidence/spx/locate.json").write_text(json.dumps(answer, indent=2) + "\n")

# Two simultaneous nonnegative scales. Fit a T spectrum at the target and
# test either a T-like or a constant-flux component at each 6 arcsec offset.
def pair(rows, k, flat):
    scale = np.array([40 / r["flux"] if flat else 1. for r in rows])
    dot = np.array([[r["dot"][0], r["dot"][k] * s] for r, s in zip(rows, scale)])
    power = np.array([[[r["power"][0], r["central"][k]*s],
                       [r["central"][k]*s, r["power"][k]*s**2]] for r, s in zip(rows, scale)])
    def fit(keep):
        g = power[keep].sum(axis=0)
        v = dot[keep].sum(axis=0)
        opt = np.linalg.solve(g, v)
        one = np.array([max(0., v[0]/g[0, 0]), 0.])
        two = np.array([0., max(0., v[1]/g[1, 1])])
        if min(opt) < 0:
            opt = max([one, two], key=lambda x: x @ v)
        return one, opt
    def score(keep, x):
        return 2 * x @ dot[keep].sum(axis=0) - x @ power[keep].sum(axis=0) @ x
    seasons = np.searchsorted(cuts, [r["mjd"] for r in rows])
    full = seasons >= 0
    one, both = fit(full)
    gains = []
    for j in range(3):
        a, b = fit(seasons != j)
        gains.append(score(seasons == j, b) - score(seasons == j, a))
    return dict(scales=both.tolist(), gain=score(full, both)-score(full, one), withheld=gains)


result = {}
for k, (x, y) in enumerate(grid, 4):
    if abs(x) + abs(y) == 6 and x*y == 0:
        result[f"{x},{y}"] = {label: pair(out, k, flat) for label, flat in [("T", False), ("flat", True)]}
Path("evidence/spx/blend.json").write_text(json.dumps(result, indent=2) + "\n")
