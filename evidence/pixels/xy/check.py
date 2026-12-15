"""Verify the distributed tables and project every center back onto the sky."""
import csv
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

BASE = Path(__file__).resolve().parent


def rows(name):
    with (BASE / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


frames = rows("frames.csv")
points = rows("centroids.csv")
ids = {r["source"] for r in rows("references.csv")}
assert len(frames) == len({f["exposure"] for f in frames}) == 36
assert len(points) == len({(p["exposure"], p["source"]) for p in points}) == 363
assert {p["source"] for p in points} == ids | {"target"} and len(ids) == 11
passed = [f for f in frames if f["target_pass"] == "True"]
assert len(passed) == 25 and len({int(float(f["mjd_utc"])) for f in passed}) == 20
assert sum(f["program"] == "2012B-0001" for f in passed) == 19
inputs = {}
for name in ("calibration.json", "additional.json"):
    for row in json.loads((BASE.parent / name).read_text()):
        inputs[str(row["exposure"])] = row
origin = np.array([22.1885805, -45.0967005])
scale = np.array([np.cos(np.deg2rad(origin[1])), 1]) * 3600000
for frame in frames:
    exp = frame["exposure"]
    data = inputs[exp]
    refs = data["reference"]
    expected = {r["id"]: np.add(r["actual"], r["raw_deviation_mas"]) for r in refs["controls"]}
    expected["target"] = np.add(data["target_xy_mas"], refs["median"])
    ps = [p for p in points if p["exposure"] == exp]
    assert len(ps) == 1 + int(frame["nref"]) and {p["source"] for p in ps} == set(expected)
    assert all(p["detector"] == frame["detector"] for p in ps)
    for p in ps:
        role = "reference"
        if p["source"] == "target":
            good = min(float(p["snr_fixed"]), float(p["snr_fit"])) >= 4
            assert str(good) == frame["target_pass"]
            role = "candidate" if good else "weak"
        assert p["role"] == role
    xy = np.array([[float(p["x"]), float(p["y"])] for p in ps])
    assert (xy >= 1).all() and (xy <= [int(frame[k]) for k in ("nx", "ny")]).all()
    wcs = WCS(fits.Header.fromtextfile(BASE / "wcs" / f"{exp}.hdr"))
    sky = wcs.all_pix2world(xy, 1)
    residual = (sky - origin) * scale - [expected[p["source"]] for p in ps]
    assert np.max(np.linalg.norm(residual, axis=1)) < 0.1, exp
    assert np.max(abs(wcs.all_world2pix(sky, 1) - xy)) < 0.01, exp
print("Verified 36 frames, 20 accepted nights, 363 centers and their sky projections")
