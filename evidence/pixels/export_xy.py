"""Refit target and reference centroids from verified image files."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS

import native as n

BASE = Path(__file__).resolve().parent


def write_table(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def measure(row, cache, output, inputs):
    path = cache / row["path"]
    archive = inputs.get(path.name, row)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != archive["sha256"]:
        raise ValueError(f"Input hash mismatch for {path.name}")
    exposure = str(row["exposure"])
    mjd = row["mjd"]
    width = row["width_pixels"]
    shift = np.array(row["reference"]["median"])
    refs = row["reference"]["controls"]
    points = []
    errors = []
    with fits.open(path, memmap=False) as hd:
        h = next(i for i in hd if i.data is not None and i.data.ndim == 2)
        if row["camera"] == "VISTA":
            kind = "VISTA_J_cutout"
            detector = str(h.header["ESO DET CHIP NO"])
            initial = n.VISTA_REF
        else:
            assert int(h.header.get("EXPNUM", hd[0].header.get("EXPNUM"))) == int(exposure)
            kind = "DECam_calibrated"
            detector = h.header.get("DETPOS", h.name)
            initial = n.ORIGIN + (n.LINE_OFFSET + n.LINE_RATE * ((mjd-n.REFERENCE)/365.25)) / n.SCALE
        if "shift_pixels" in row:
            kind = "DECam_raw"
            active = re.fullmatch(r"\[(\d+):\d+,(\d+):\d+\]", h.header["DATASEC"])
            for k in (1, 2):
                h.header[f"CRPIX{k}"] += int(active[k]) - 1
                h.header[f"CRPIX{k}"] += row["shift_pixels"][k-1]
        wcs = WCS(h.header).celestial
        cards = wcs.to_header(relax=True).tostring(sep="\n", padding=False)
        (output / "wcs" / f"{exposure}.hdr").write_text("\n".join(s.rstrip() for s in cards.splitlines())+"\n")
        for ref in [None, *refs]:
            if ref is None:
                seed = initial + shift/n.SCALE
                expected = row["target_xy_mas"] + shift
            else:
                seed = n.ORIGIN + np.array(ref["actual"])/n.SCALE
                expected = np.add(ref["actual"], ref["raw_deviation_mas"])
            px = wcs.all_world2pix([seed], 0, quiet=True)[0]
            model = n.fit(n.stamp(h.data, px, 7), width)
            xy = px + model["dxdy"]
            measured = n.tangent(wcs.all_pix2world([xy], 0)[0])
            errors.append(float(np.linalg.norm(measured - expected)))
            role = "reference"
            if ref is None:
                passed = min(model["snr"], model["free_snr"]) >= 4
                role = "candidate" if passed else "weak"
            points.append(dict(
                exposure=exposure, detector=detector, source=ref["id"] if ref else "target",
                x=xy[0]+1, y=xy[1]+1, sigma_x=model["sigma"][0], sigma_y=model["sigma"][1],
                snr_fixed=model["snr"], snr_fit=model["free_snr"], role=role))
        if not max(errors) < 0.1:
            raise ValueError(f"Position mismatch in {exposure}: {max(errors)} mas")
        frame = dict(
            exposure=exposure, detector=detector, kind=kind, band=row["band"], mjd_utc=mjd,
            object_name=hd[0].header.get("OBJECT", ""), psf_sigma_x=width[0], psf_sigma_y=width[1],
            program=h.header.get("PROPID", hd[0].header.get("PROPID", "VHS")),
            nx=h.data.shape[1], ny=h.data.shape[0], nref=len(refs), target_pass=passed,
            max_replay_delta_mas=max(errors), file=path.name, sha256=digest, url=archive["url"])
    return frame, points


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("images", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    warnings.simplefilter("ignore", FITSFixedWarning)
    (args.output / "wcs").mkdir(parents=True, exist_ok=True)
    with (BASE / "chips.csv").open() as f:
        inputs = {r["name"]: r for r in csv.DictReader(f)}
    rows = json.loads((BASE / "calibration.json").read_text())
    rows.extend(json.loads((BASE / "additional.json").read_text()))
    frames, points = [], []
    for row in sorted(rows, key=lambda r: r["mjd"]):
        frame, measured = measure(row, args.images, args.output, inputs)
        frames.append(frame)
        points.extend(measured)
    ids = {r["source"] for r in points if r["role"] == "reference"}
    stars = [g for g in json.loads((BASE / "gaia.json").read_text()) if g["id"] in ids]
    assert len(stars) == len(ids) == 11 and len(points) == 363 and len(frames) == 36
    write_table(args.output / "frames.csv", frames)
    write_table(args.output / "centroids.csv", points)
    write_table(args.output / "references.csv", [
        dict(source=g["id"], ra_deg=g["sky"][0], dec_deg=g["sky"][1],
             ref_epoch_jyear=g["epoch"], pmra_masyr=g["pm"][0], pmdec_masyr=g["pm"][1],
             parallax_mas=g["parallax"], G=g["mag"], BP_RP=g["color"]) for g in stars])
    print("Refitted 36 targets and 327 reference-star measurements")


if __name__ == "__main__":
    main()
