"""Check each exposure against the released WCS and measurements, without images."""

import argparse
import csv
import io
import zipfile
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
XY = HERE.parent / "xy"
PACK = HERE / "CWISE-J012845-25.zip"
NAME = "CWISE J012845.26-450548.0"


def read(name):
    with (XY / name).open() as f:
        return list(csv.DictReader(f))


def check(path, frame, centers):
    e = frame["exposure"]
    passed = frame["target_pass"] == "True"
    with fits.open(path) as hd:
        hd.verify("exception")
        assert len(hd) == 2 and hd[1].name == "OBJECTS"
        d = hd[1].data
        h = hd[1].header
        for k in (
            "OBJECT",
            "MJD",
            "TARRA",
            "TARDEC",
            "EXPOSURE",
            "DETECTOR",
            "FILTER",
            "TARPASS",
            "SHA256",
        ):
            assert hd[0].header[k] == h[k]
        assert h["OBJECT"] == NAME and h["EXPOSURE"] == e
        assert h["TARPASS"] == passed and h["DETECTOR"] == frame["detector"]
        assert h["FILTER"] == frame["band"] and h["SHA256"] == frame["sha256"]
        assert abs(h["MJD"] - float(frame["mjd_utc"])) < 1e-8 and h["TIMESYS"] == "UTC"
        assert h["BOXSIZE"] == 300 and 0 < h["COVERAGE"] <= 1
        for k in "x y errx erry ra dec mag flux snr fit_rms".split():
            assert np.isfinite(d[k]).all(), (e, k)
        assert min(d["errx"]) > 0 and min(d["erry"]) > 0 and min(d["flux"]) > 0
        assert np.array_equal(d["id"], np.arange(1, len(d) + 1))
        assert d["is_target"].sum() == 1 and d["is_target"][0] and h["TARROW"] == 1
        assert bool(d["flags"][0] & 32) == (not passed)
        assert min(d["snr"][1:]) >= 5
        np.testing.assert_allclose(
            d["mag"], h["MAGZP"] - 2.5 * np.log10(d["flux"]), atol=1e-8, rtol=0
        )
        target = next(t for t in centers if t["source"] == "target")
        for field, orig in zip(
            ("x", "y", "errx", "erry", "snr"),
            ("x", "y", "sigma_x", "sigma_y", "snr_fit"),
        ):
            assert d[field][0] == float(target[orig]), (e, field)
        xy = np.c_[d["x"], d["y"]]
        assert np.all((xy >= 8) & (xy <= [int(frame["nx"]) - 7, int(frame["ny"]) - 7]))
        if h["KIND"] == "DECam_raw":
            assert np.all((xy >= [64, 8]) & (xy <= [2097, 4089]))
        if h["STRIPE"]:
            assert min(abs(d["x"] - h["STRIPE"])) > 2
        assert not cKDTree(xy).query_pairs(2.5)
        sky = np.c_[d["ra"], d["dec"]]
        center = [h["TARRA"], h["TARDEC"]]
        np.testing.assert_allclose(sky[0], center, atol=1e-9, rtol=0)
        w = WCS(fits.Header.fromtextfile(XY / "wcs" / (e + ".hdr")))
        np.testing.assert_allclose(w.all_pix2world(xy, 1), sky, atol=1e-9, rtol=0)
        scale = np.array([3600 * np.cos(np.deg2rad(center[1])), 3600])
        assert np.max(abs((sky - center) * scale)) <= 150.000001
        errors = []
        for c in centers:
            if c["source"] == "target":
                continue
            p = [float(c["x"]), float(c["y"])]
            if max(abs((w.all_pix2world([p], 1)[0] - center) * scale)) > 150:
                continue
            idx = np.flatnonzero(d["gaia_id"] == c["source"])
            assert len(idx) == 1, (e, c["source"])
            errors.append(np.linalg.norm(xy[idx[0]] - p))
        assert len(errors) == sum(d["gaia_id"] != "") and max(errors) < 0.15
        return dict(
            file=path.relative_to(HERE).as_posix(),
            exposure=e,
            detector=h["DETECTOR"],
            band=h["FILTER"],
            mjd_utc=h["MJD"],
            target_pass=passed,
            rows=len(d),
            unflagged_field=int(sum(d["flags"][1:] == 0)),
            gaia_matches=len(errors),
            max_gaia_difference_pix=round(max(errors), 5),
            coverage=h["COVERAGE"],
            target_snr=round(d["snr"][0], 3),
            target_mag=round(d["mag"][0], 3),
            mag_reference=h["MAGREF"],
            calibration_pairs=h["NZP"],
        )


def manifest(rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--package",
        action="store_true",
        help="Regenerate index.csv and the accepted-only ZIP",
    )
    args = parser.parse_args()
    files = list(HERE.glob("*.fits")) + list((HERE / "weak").glob("*.fits"))
    centers = read("centroids.csv")
    rows = []
    for f in read("frames.csv"):
        e = f["exposure"]
        (path,) = [p for p in files if "_" + e + "_" in p.name]
        assert (path.parent == HERE) == (f["target_pass"] == "True")
        rows.append(check(path, f, [c for c in centers if c["exposure"] == e]))
    good = [r for r in rows if r["target_pass"]]
    assert len(good) == 25 and len(files) == len(rows) == 36
    index = HERE / "index.csv"
    payload = {r["file"]: (HERE / r["file"]).read_bytes() for r in good}
    payload["index.csv"] = manifest(good)
    payload["README.md"] = (HERE / "README.md").read_bytes()
    if args.package:
        index.write_bytes(manifest(rows))
        with zipfile.ZipFile(PACK, "w") as z:
            for filename, data in payload.items():
                z.writestr(
                    zipfile.ZipInfo(filename), data, compress_type=zipfile.ZIP_DEFLATED
                )
    assert index.read_bytes() == manifest(rows)
    with zipfile.ZipFile(PACK) as z:
        assert sorted(z.namelist()) == sorted(payload)
        for name, data in payload.items():
            assert z.read(name) == data
    for sample in (good, [r for r in rows if not r["target_pass"]]):
        print(
            len(sample),
            "files,",
            sum(r["rows"] for r in sample),
            "rows,",
            sum(r["gaia_matches"] for r in sample),
            "reference matches, max pixel difference",
            max(r["max_gaia_difference_pix"] for r in sample),
        )


if __name__ == "__main__":
    main()
