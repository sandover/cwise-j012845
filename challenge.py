"""Hold out complete seasons, then challenge the best standard with a wider library."""

import compare as c
from compare import np, ZipFile, Path, json, re, StringIO

# Group the three campaigns using gaps in actual visit times.
times = sorted(set(float(r["mjd"]) for r in c.old + c.new))
cuts = [(a + b) / 2 for a, b in zip(times, times[1:]) if b - a > 55]
assert len(cuts) == 2, cuts


def campaign(r):
    return int(np.searchsorted(cuts, float(r["mjd"])))


rows = c.old + c.new
sets = [[r for r in rows if campaign(r) == j] for j in range(3)]


def detail(s):
    a, x, y, e = s
    d = c.scores(s)
    best = d["best"]["T"]
    d["winner"] = c.models[best["k"]]["name"]
    d["margin"] = (
        min(d["line"], d["best"]["M"]["chi"], d["best"]["L"]["chi"]) - best["chi"]
    )
    return d


out = dict(cuts=cuts)
out["seasons"] = []
for j, test in enumerate(sets):
    train = [r for r in rows if campaign(r) != j]
    s = c.sample(test)
    a, x, y, e = s
    d = detail(s)
    trainfit = detail(c.sample(train))
    d["train"] = trainfit
    d["predict"] = {
        g: float(np.sum(((y - a[:, r["k"]] * r["amplitude"]) / e) ** 2))
        for g, r in trainfit["best"].items()
    }
    out["seasons"].append(d)
    print(j, d["n"], d["best"]["T"]["type"], round(d["margin"], 2), d["predict"])
a, x, y, e = c.sample(rows)
out["omit"] = {}
for lo, hi in [(0.95, 1.13), (1.13, 1.35), (1.45, 1.8), (1.95, 2.35)]:
    ok = (x < lo) | (x > hi)
    out["omit"][str(lo)] = detail((a[ok], x[ok], y[ok], e[ok]))


def with_base(a, y, e):
    columns = (a - np.average(a, weights=e**-2, axis=0)) / e[:, None]
    v = (y - np.average(y, weights=e**-2)) / e
    gain = np.maximum(columns.T @ v, 0) ** 2 / np.sum(columns**2, axis=0)
    return {
        g: float(max(gain[k] for k, m in enumerate(c.models) if m["group"] == g))
        for g in "MLT"
    }


out["free_constant_gain"] = with_base(a, y, e)
blocks = []
for group in sets:
    weeks = sorted({r["filename"].split("_")[1] for r in group})
    pieces = [
        c.sample([r for r in group if r["filename"].split("_")[1] == w]) for w in weeks
    ]
    blocks.append([s for s in pieces if len(s[1])])
rng = np.random.default_rng(2718)
ranks = []
for _ in range(2000):
    pieces = [b[i] for b in blocks for i in rng.integers(len(b), size=len(b))]
    s = tuple(np.concatenate(v) for v in zip(*pieces))
    d = detail(s)
    ranks.append((d["margin"], d["best"]["T"]["type"][-1]))
from collections import Counter

out["weeks"] = [len(b) for b in blocks]
out["bootstrap"] = dict(
    favor_T=int(sum(margin > 0 for margin, t in ranks)),
    best_T=Counter(t for margin, t in ranks),
    margin=np.percentile([m for m, t in ranks], [5, 50, 95]).tolist(),
)
print(out["bootstrap"], out["free_constant_gain"])
for group, label in [("ldwarf", "L"), ("tdwarf", "T"), ("subdwarf", "S")]:
    with ZipFile(c.root / (group + ".zip")) as z:
        for name in z.namelist():
            if not name.endswith(".txt"):
                continue
            body = z.read(name).decode(errors="replace")
            raw = np.loadtxt(StringIO(body))
            wave, flux = raw[:, :2].T
            valid = np.isfinite(wave + flux)
            wave, flux = wave[valid], flux[valid]
            if (
                len(wave) < 20
                or wave.min() > 0.92
                or wave.max() < 2.4
                or not np.all(np.diff(wave) > 0)
            ):
                continue
            types = re.findall(
                r"# (?:Optical|Near infrared) spectral type:[ \t]*([^\n\r]+)", body
            )
            c.models.append(
                dict(
                    name=name,
                    group=label,
                    x=wave,
                    y=flux * wave**2,
                    type=types,
                    types=types,
                )
            )
out["count"] = Counter(m["group"] for m in c.models)
out["library"] = {}
for key, sample in [("old", c.old), ("additional", c.new), ("all", rows)]:
    a, x, y, e = c.sample(sample)
    v = y / e
    w = a / e[:, None]
    chi = v @ v - np.maximum(v @ w, 0) ** 2 / np.sum(w * w, axis=0)
    results = [
        dict(group=m["group"], name=m["name"], types=m["types"], chi=chi[k])
        for k, m in enumerate(c.models)
    ]
    results.sort(key=lambda r: r["chi"])
    out["library"][key] = results
    print(
        key,
        [
            (g, r["name"], r["types"], round(r["chi"], 1))
            for g in "MLTS"
            for r in [next(v for v in results if v["group"] == g)]
        ],
    )
Path("challenge.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
