"""Compare SPHEREx channels with SpeX standards independently of broadband colors."""

from pathlib import Path
from zipfile import ZipFile
from io import StringIO
import csv, gzip, json, re, sys, hashlib
import numpy as np

root = Path(sys.argv[1])


def read(p):
    with gzip.open(p, "rt") if str(p).endswith(".gz") else open(p) as f:
        return list(csv.DictReader(f))


old = read("data/spx-per-image.csv.gz")
new = read(sys.argv[2])


def ids(rows):
    return {r["filename"].split("_spx_")[0] for r in rows}


assert not ids(old) & ids(new)
models = []
for group in "mlt":
    file = root / (group + "dwarfstd.zip")
    with ZipFile(file) as z:
        for entry in z.namelist():
            if not entry.endswith(".txt"):
                continue
            body = z.read(entry).decode(errors="replace")
            types = re.findall(
                r"# (?:Optical|Near infrared) spectral type:[ \t]*([^\n\r]+)", body
            )
            raw = np.loadtxt(StringIO(body))
            x, y = raw[:, :2].T
            ok = np.isfinite(x + y)
            x, y = x[ok], y[ok] * x[ok] ** 2
            assert np.all(np.diff(x) > 0)
            models.append(
                dict(
                    group=group.upper(),
                    name=entry,
                    types=types,
                    x=x,
                    y=y,
                    sha=hashlib.sha256(z.read(entry)).hexdigest(),
                )
            )


def sample(rows, mode="neighbors-plane", offset=(0, 0), mask=True):
    use = [
        r
        for r in rows
        if r["mode"] == mode
        and (int(r["east_arcsec"]), int(r["north_arcsec"])) == offset
    ]
    x, w, y, e = np.array(
        [
            [
                float(r[k])
                for k in ("wavelength_um", "bandwidth_um", "flux_ujy", "error_ujy")
            ]
            for r in use
        ]
    ).T
    ok = (x >= 0.95) & (x <= 2.35) & (e > 0) & np.isfinite(y + e)
    if mask:
        ok &= ~(((x >= 1.35) & (x <= 1.45)) | ((x >= 1.8) & (x <= 1.95)))
    x, w, y, e = x[ok], w[ok], y[ok], e[ok]
    if not len(x):
        return np.empty((0, len(models))), x, y, e
    grid = x[:, None] + w[:, None] * np.linspace(-0.5, 0.5, 31)
    cols = []
    for m in models:
        wave = m["x"]
        assert wave.min() <= grid.min() and wave.max() >= grid.max(), m["name"]
        cols.append(np.interp(grid, wave, m["y"]).mean(axis=1))
    return np.array(cols).T, x, y, e


def scores(s):
    a, x, y, e = s

    def loss(delta):
        return np.sum((delta / e) ** 2)

    c = a / e[:, None]
    v = y / e
    beta = np.maximum(0, (c.T @ v) / np.sum(c * c, axis=0))
    chi = np.sum((v[:, None] - c * beta) ** 2, axis=0)
    linear = np.c_[np.ones_like(x), x] / e[:, None]
    slope = np.linalg.lstsq(linear, v, rcond=None)[0]
    best = {}
    for g in "MLT":
        k = min(
            (j for j, m in enumerate(models) if m["group"] == g), key=lambda j: chi[j]
        )
        best[g] = dict(k=k, type=models[k]["types"], chi=chi[k], amplitude=beta[k])
    return dict(
        n=len(x),
        null=loss(y),
        flat=loss(y - np.average(y, weights=e**-2)),
        line=loss(y - e * (linear @ slope)),
        best=best,
    )


out = {}
for mode in ["neighbors-plane", "neighbors-constant", "alone-plane"]:
    for mask in (True, False):
        splits = [sample(rows, mode, mask=mask) for rows in (old, new, old + new)]
        trial = {key: scores(s) for key, s in zip(["old", "new", "all"], splits)}
        a, x, y, e = splits[1]
        trial["predict_new"] = {
            g: np.sum(((y - a[:, r["k"]] * r["amplitude"]) / e) ** 2)
            for g, r in trial["old"]["best"].items()
        }
        out[mode + ("-masked" if mask else "-full")] = trial
        print(
            mode,
            mask,
            [
                (
                    t["n"],
                    round(t["line"], 1),
                    [(v["type"][-1:], round(v["chi"], 1)) for v in t["best"].values()],
                )
                for t in list(trial.values())[:3]
            ],
        )
offsets = sorted({(int(r["east_arcsec"]), int(r["north_arcsec"])) for r in old})
out["offsets"] = {str(o): scores(sample(old + new, offset=o)) for o in offsets}
out["library"] = [{k: v for k, v in m.items() if k not in ("x", "y")} for m in models]
Path("results.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
a, x, y, e = sample(old + new)
t = out["neighbors-plane-masked"]["all"]
with open("shape.csv", "w") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["um", "uJy", "error", "M", "L", "T", "split"])
    n = out["neighbors-plane-masked"]["old"]["n"]
    for j in np.argsort(x):
        w.writerow(
            [
                x[j],
                y[j],
                e[j],
                *[a[j, r["k"]] * r["amplitude"] for r in t["best"].values()],
                "old" if j < n else "new",
            ]
        )
