"""Direct joint profile fit. Usage: python pixels.py detector_directory."""

import sys, json, warnings
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from astropy.wcs import FITSFixedWarning

import csv, hashlib
from optical import Exposure
from parallax import refraction_basis

warnings.simplefilter("ignore", FITSFixedWarning)
z = y = extra = Path(sys.argv[1])
with open("chips.csv") as source:
    for r in csv.DictReader(source):
        if hashlib.sha256((z / r["name"]).read_bytes()).hexdigest() != r["sha256"]:
            raise ValueError(r["name"])
all_frames = [Exposure(r, z, y) for r in json.load(open("calibration.json"))]
original = all_frames[:15]
added = all_frames[15:]
def strong(f):
    return min(f.row["free_snr"], f.row["target_snr"]) >= 4



assert len(all_frames) == 30


def solve(frames, prior=True, width=1, trial=False):
    t = np.array([f.row["mjd"] for f in frames])
    Y = np.array([f.row["band"] == "Y" for f in frames])
    air = refraction_basis(t)
    annual = np.array([f.row["epoch_factor"] for f in frames])
    plate = np.kron(
        np.column_stack([np.ones(len(t)), (t - 57170) / 365.25, Y]), np.eye(2)
    )
    A = np.column_stack(
        [
            plate,
            (air * (~Y)[:, None]).ravel(),
            (air * Y[:, None]).ravel(),
            annual.ravel(),
        ]
    ).reshape(len(t), 2, 9)
    inverse = np.array([f.inverse for f in frames])
    center = np.array([f.raw_origin - f.registration for f in frames])
    ivar = np.array([f.inv_width**2 for f in frames])[:, None, :] / width**2
    u = np.array([f.u for f in frames])
    q = np.array([f.q for f in frames])
    data = np.array([f.centered / f.noise for f in frames])

    def score(beta):
        pts = A @ beta
        offset = np.einsum("nij,nj->ni", inverse, pts - center)
        d = u - offset[:, None, :]
        psf = np.exp(-0.5 * (d * d * ivar).sum(axis=2))
        p = psf - np.einsum("nki,ni->nk", q, np.einsum("nki,nk->ni", q, psf))
        amp = np.maximum(0, (p * data).sum(axis=1)) / (p * p).sum(axis=1)
        loss = -np.sum(amp * (p * data).sum(axis=1))
        grad = -2 * np.einsum(
            "nk,nki,nij,njl->l",
            amp[:, None] * (data - amp[:, None] * p) * psf,
            d * ivar,
            inverse,
            A,
        )
        if prior:
            loss += np.sum((beta[4:8] / 40) ** 2)
            grad[4:8] += beta[4:8] / 800
        return loss, grad

    start = np.array([-360.0, 310.0, 405.0, 90.0, 0.0, 0.0, 0.0, 0.0, 50.0])
    if width == 1:
        expected = -sum(f.power(x) for f, x in zip(frames, A @ start))
        assert abs(expected - score(start)[0]) < 1.0e-5
    grad = score(start)[1]
    assert np.allclose(
        grad,
        [
            (score(start + h)[0] - score(start - h)[0]) / 0.002
            for h in np.eye(9) * 0.001
        ],
        atol=1.0e-5,
    )

    def opt(b, par=None):
        def fun(x):
            loss, g = score(np.r_[x, par] if par is not None else x)
            return loss, g[: len(x)]

        res = minimize(
            fun,
            b if par is None else b[:-1],
            jac=True,
            method="BFGS",
            options={"gtol": 1.0e-6},
        )
        assert np.linalg.norm(res.jac) < 1e-4, res
        return res

    if trial:
        return opt(start, 125).fun - opt(start, 15).fun
    best = min([opt(start), opt(start + np.eye(9)[-1] * 90)], key=lambda r: r.fun)
    curve = {str(k): float(opt(best.x, k).fun - best.fun) for k in [0, 15, 50, 84, 125]}
    assert min(curve.values()) >= -1e-4
    return dict(n=len(t), mas=best.x[-1], fit=best.x.tolist(), delta=curve)


out = {}
for name, frames in [
    ("previous", list(filter(strong, original))),
    ("qualified", list(filter(strong, all_frames))),
    ("all", all_frames),
]:
    for key, fs, p, w in [
        ("baseline", frames, True, 1),
        ("free", frames, False, 1),
        ("omit470209", [f for f in frames if f.row["exposure"] != 470209], True, 1),
        ("narrow", frames, True, 0.85),
        ("wide", frames, True, 1.15),
    ]:
        r = solve(fs, p, w)
        print(
            name,
            key,
            r["n"],
            round(r["mas"], 2),
            round(r["delta"]["15"], 2),
            round(r["delta"]["125"], 2),
            flush=True,
        )
        out[name + " " + key] = r
Path("pixels.json").write_text(json.dumps(out, indent=2) + "\n")
