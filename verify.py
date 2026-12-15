"""Check released data and optionally compare a fresh run with the saved results."""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def read_csv(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle))


def read_json(path):
    return json.loads(path.read_text())


def observation_key(row):
    return tuple(sorted(row.items()))


def sample_key(wave, flux, error, split):
    return float(wave), float(flux), float(error), split


def check_saved_results():
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        require(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest,
                f"Checksum mismatch: {name}")

    observations = read_csv(ROOT / "data/spectrum.csv")
    images = read_csv(ROOT / "data/images.csv")
    records = {row["filename"]: row for row in images}
    require(len(images) == len(records) == 395 and
            set(records) == {row["filename"] for row in observations}, "Image index differs")
    require(Counter(row["collection"] for row in images) ==
            {"spherex_dr1": 247, "spherex_qr3": 148}, "Unexpected release counts")
    for name, row in records.items():
        prefix = "level2_" + row["obs_id"] + "D" + row["detector"] + "_spx_"
        release = row["collection"].split("_")[1]
        url = f"https://irsa.ipac.caltech.edu/ibe/data/spherex/{release}/level2/"
        require(name.startswith(prefix) and row["url"].startswith(url)
                and row["url"].endswith("/" + name), f"Incorrect IRSA locator for {name}")
    first, second = [{records[r["filename"]]["obs_id"] for r in observations
                      if r["sample"] == sample} for sample in ("earlier", "additional")]
    require(len(first | second) == 207 and len(first & second) == 67, "Observation overlap differs")

    earlier = read_csv(ROOT / "data/spx-per-image.csv.gz")
    additional = read_csv(ROOT / "data/measurements.csv.gz")

    def detector_ids(rows):
        return {row["filename"].split("_spx_", 1)[0] for row in rows}

    require(detector_ids(earlier).isdisjoint(detector_ids(additional)),
            "The two samples share detectors")
    central = [
        dict(row, sample=sample)
        for sample, rows in [("earlier", earlier), ("additional", additional)]
        for row in rows
        if (row["mode"], row["east_arcsec"], row["north_arcsec"])
        == ("neighbors-plane", "0", "0")
    ]
    require(len(observations) == 395 and
            Counter(map(observation_key, observations)) == Counter(map(observation_key, central)),
            "The 395-row spectrum must equal the central rows in both released samples")

    selected = []
    expected = []
    split_names = {"earlier": "old", "additional": "new"}
    for row in observations:
        wave, flux, error, split = sample_key(
            row["wavelength_um"], row["flux_ujy"], row["error_ujy"], split_names[row["sample"]]
        )
        if (0.95 <= wave <= 2.35 and error > 0 and math.isfinite(flux + error)
                and not (1.35 <= wave <= 1.45 or 1.8 <= wave <= 1.95)):
            selected.append((records[row["filename"]]["obs_id"], float(row["mjd"])))
            expected.append((wave, flux, error, split))
    require(len({obs for obs, _ in selected}) == len({mjd for _, mjd in selected}) == 123,
            "Expected 123 distinct fitted observation IDs and timestamps")
    print("395 detector measurements, 207 observation IDs, 123 distinct IDs in the fit")

    shape = read_csv(ROOT / "shape.csv")
    actual = [sample_key(row["um"], row["uJy"], row["error"], row["split"]) for row in shape]
    require(len(actual) == 123 and Counter(actual) == Counter(expected),
            "The 123-row shape table must equal the eligible observations including errors and sample")
    res = read_json(ROOT / "results.json")["neighbors-plane-masked"]
    counts = Counter(row["split"] for row in shape)
    counts["all"] = len(shape)
    for split, n in counts.items():
        require(n == res[split]["n"], f"Incorrect fit count for {split}")
        require(res[split]["best"]["T"]["type"] == ["T4"], f"Unexpected T standard for {split}")
    for group in "MLT":
        chi = math.fsum(
            ((float(row["uJy"]) - float(row[group])) / float(row["error"])) ** 2
            for row in shape
        )
        print(f"{group} weighted squared residual: {chi:.2f}")
        require(math.isclose(chi, res["all"]["best"][group]["chi"], abs_tol=1e-8),
                f"Incorrect full-sample score for {group}")

    seasons = read_json(ROOT / "challenge.json")["seasons"]
    require(len(seasons) == 3 and sum(season["n"] for season in seasons) == len(shape),
            "The three held-out seasons must partition the fitted observations")
    for season in seasons:
        scores = season["predict"]
        require(scores["T"] < min(scores["M"], scores["L"]),
                "T must give the lowest predicted score in each season")

    delta = read_json(ROOT / "data/pixels.json")["all baseline"]["delta"]
    stress = read_json(ROOT / "data/stress.json")["scores"]
    require([sum(v >= delta["125"] - delta["15"] for v in stress[k]) for k in ["125", "15"]]
            == [2, 86], "Artificial-track stress counts differ")


def compare_values(saved, replay, field):
    if type(saved) is not type(replay):
        require(False, f"Different value type in {field}")
    if isinstance(saved, dict):
        require(saved.keys() == replay.keys(), f"Different keys in {field}")
        for key, value in saved.items():
            compare_values(value, replay[key], f"{field}.{key}")
    elif isinstance(saved, list):
        require(len(saved) == len(replay), f"Different list length in {field}")
        for index, (a, b) in enumerate(zip(saved, replay)):
            compare_values(a, b, f"{field}[{index}]")
    elif isinstance(saved, float):
        require(math.isclose(saved, replay, rel_tol=1e-9, abs_tol=1e-8),
                f"Different number in {field}: {saved} vs {replay}")
    else:
        require(saved == replay, f"Different value in {field}: {saved!r} vs {replay!r}")


def check_replay(directory):
    for name in ("results.json", "challenge.json", "metal.json"):
        compare_values(read_json(ROOT / name), read_json(directory / name), name)
    columns = ("um", "uJy", "error", "M", "L", "T")

    def shape_values(path):
        rows = read_csv(path)
        return sorted([row["split"], *(float(row[key]) for key in columns)] for row in rows)

    compare_values(shape_values(ROOT / "shape.csv"),
                   shape_values(directory / "shape.csv"), "shape.csv")
    print("Replayed scores, rankings, and shape table agree")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, help="directory with freshly generated fit results")
    args = parser.parse_args()
    check_saved_results()
    if args.replay is not None:
        check_replay(args.replay)
    print("All checks passed")


if __name__ == "__main__":
    main()
