"""Challenge a T-like spectrum with displaced apertures and synthetic alternatives.

Run in a disposable checkout. Importing compare regenerates results.json and shape.csv.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import compare as c

rows = c.old + c.new
cuts = json.loads(Path("challenge.json").read_text())["cuts"]
groups = [np.flatnonzero([m["group"] == g for m in c.models]) for g in "MLT"]


def folds(offset):
    samples = [c.sample([r for r in rows if np.searchsorted(cuts, float(r["mjd"])) == season],
                        offset=offset) for season in range(3)]
    a, _, y, e = (np.concatenate(col) for col in zip(*samples))
    season = np.repeat(np.arange(3), [len(s[1]) for s in samples])
    return a / e[:, None], y / e, season


def test(a, values, season):
    """Choose the template and scale on two seasons and evaluate the third."""
    margins = []
    for j in range(3):
        fit = season != j
        xy = np.maximum(0, values[:, fit] @ a[fit])
        scale = xy / np.sum(a[fit] ** 2, axis=0)
        losses = []
        for g in groups:
            top = g[np.argmax((xy * scale)[:, g], axis=1)]
            model = a[~fit][:, top].T * scale[np.arange(len(values)), top, None]
            losses.append(np.sum((values[:, ~fit] - model) ** 2, axis=1))
        # A T model must also beat a zero-flux prediction.
        losses.append(np.sum(values[:, ~fit] ** 2, axis=1))
        margins.append(np.minimum.reduce([losses[0], losses[1], losses[3]]) - losses[2])
    return np.array(margins).T


offsets = sorted({(int(r["east_arcsec"]), int(r["north_arcsec"])) for r in c.old})
out = {"offsets": {}, "simulations": {}}
for offset in offsets:
    a, y, season = folds(offset)
    out["offsets"][str(offset)] = dict(n=len(y), margins=test(a, y[None], season)[0].tolist())

a, y, season = folds((0, 0))
assert len(y) == 123
target = test(a, y[None], season)[0]
rng = np.random.default_rng(48151)
trials = 5000
out["trials_per_model"] = trials
# Include the best observed M and L alternatives, plus T as a recovery check.
best = c.scores(c.sample(rows))["best"]
models = {"empty": np.zeros_like(y)}
for family, m in best.items():
    models[family] = a[:, m["k"]] * m["amplitude"]
for name, mean in models.items():
    for common in (0, 1):
        values = mean + rng.normal(size=(trials, len(y)))
        if common:
            values += rng.normal(size=(trials, 3))[:, season]
        margins = test(a, values, season)
        sweep = np.all(margins > 0, axis=1)
        out["simulations"][f"{name}_shared{common}"] = dict(
            sweep=int(sweep.sum()),
            sweep_and_total=int(np.sum(sweep & (margins.sum(axis=1) >= target.sum()))),
        )
Path("evidence/controls.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
print(out)
