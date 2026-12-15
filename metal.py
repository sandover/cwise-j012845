"""Fit published Figure 13 spectra to the measurements at the target's position."""

from collections import defaultdict
from pathlib import Path
import csv
import gzip
import hashlib
import json
import re
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
PREVIOUS = HERE / "data/spx-per-image.csv.gz"
ADDITIONAL = HERE / "data/measurements.csv.gz"


def read_measurements(path, split):
    with gzip.open(path, "rt") as handle:
        return [
            (split, *[float(row[key]) for key in
                      ("mjd", "wavelength_um", "bandwidth_um", "flux_ujy", "error_ujy")])
            for row in csv.DictReader(handle)
            if row["mode"] == "neighbors-plane"
            and (row["east_arcsec"], row["north_arcsec"]) == ("0", "0")
        ]


def read_models(path):
    spectra = defaultdict(list)
    for line in path.read_text().splitlines()[24:]:
        name, instrument, spectral_type = (
            line[:11].strip(), line[12:34].strip(), line[35:43].strip()
        )
        if not re.fullmatch(r"(?:d|d/sd|sd|esd)T[0-9.]+", spectral_type):
            continue
        # The first row of this object's spectrum has a different type from the
        # other 108. Use its Table 11 type to keep the published spectrum intact.
        if name == "J0004-1336":
            spectral_type = "d/sdT2.0"
        wave = float(line[44:51])
        flux = float(line[52:62]) if line[52:62].strip() else np.nan
        spectra[name, instrument, spectral_type].append((wave, flux))
    return spectra


def fit(design, flux, error):
    data = flux / error
    design = design / error[:, None]
    amplitude = np.maximum(data @ design, 0) / np.sum(design**2, axis=0)
    return amplitude, np.sum((data[:, None] - design * amplitude)**2, axis=0)


def compare(spectra, measurement, cuts):
    split, mjd, wave, width, flux, error = measurement.T
    grid = wave[:, None] + width[:, None] * np.linspace(-0.5, 0.5, 31)
    keep = (wave >= 0.95) & (wave <= 2.35) & (error > 0) & np.isfinite(flux + error)
    keep &= ~(((wave >= 1.35) & (wave <= 1.45)) | ((wave >= 1.80) & (wave <= 1.95)))
    design = []
    for records in spectra.values():
        template_wave, template_flux = np.array(records).T
        assert np.all(np.diff(template_wave) > 0)
        # Leave invalid bins in the interpolation grid to propagate missing coverage.
        # The published flux densities are normalized in wavelength space.
        sampled = np.interp(grid, template_wave, template_flux * template_wave**2,
                            left=np.nan, right=np.nan)
        design.append(sampled.mean(axis=1))
    design = np.array(design).T
    initial_count = int(keep.sum())
    keep &= np.isfinite(design).all(axis=1)
    split, mjd, wave, flux, error = (column[keep] for column in (split, mjd, wave, flux, error))
    design = design[keep]
    names = list(spectra)
    families = {kind: [i for i, (_, _, t) in enumerate(names) if t.split("T")[0] == kind]
                for kind in ("d", "d/sd", "sd", "esd")}

    def score(train, test):
        scale, train_loss = fit(design[train], flux[train], error[train])
        test_loss = np.sum(((flux[test, None] - design[test] * scale) /
                            error[test, None])**2, axis=0)
        return {
            "n_train": int(train.sum()), "n_test": int(test.sum()),
            "best_by_family": {
                kind: names[min(indices, key=lambda i: train_loss[i])][0]
                for kind, indices in families.items()
            },
            "ranked": [
                {"object": names[i][0], "instrument": names[i][1], "type": names[i][2],
                 "amplitude": scale[i], "train": train_loss[i], "test": test_loss[i]}
                for i in np.argsort(train_loss)
            ],
        }

    all_rows = np.ones(len(wave), dtype=bool)
    seasons = np.searchsorted(cuts, mjd)
    return {
        "eligible_before_coverage": initial_count,
        "wavelength_range_um": [float(wave.min()), float(wave.max())],
        "all": score(all_rows, all_rows),
        "old": score(split == 0, split == 0),
        "additional": score(split == 1, split == 1),
        "predict_additional": score(split == 0, split == 1),
        "predict_seasons": [score(seasons != j, seasons == j) for j in range(3)],
    }


def main():
    source = Path(sys.argv[1])
    specs = read_models(source)
    measurement = np.array(read_measurements(PREVIOUS, 0) + read_measurements(ADDITIONAL, 1))
    times = np.unique(measurement[:, 1])
    cuts = (0.5 * (times[:-1] + times[1:]))[np.diff(times) > 55]
    assert len(cuts) == 2
    mid_t = {key: value for key, value in specs.items() if 3 <= float(key[2].split("T")[1]) <= 6}
    results = {
        "sha256": {
            name: hashlib.sha256(path.read_bytes()).hexdigest()
            for name, path in (("dbf13.txt", source), (PREVIOUS.name, PREVIOUS),
                               (ADDITIONAL.name, ADDITIONAL))
        },
        "season_mjd_cuts": cuts.tolist(),
        "all_t": compare(specs, measurement, cuts),
        "mid_t": compare(mid_t, measurement, cuts),
    }
    (HERE / "metal.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
