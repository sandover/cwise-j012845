"""Verify the frozen inputs and recompute the three full-sample template scores."""

import csv, hashlib, json, math
from pathlib import Path

for line in Path("SHA256SUMS").read_text().splitlines():
    digest, name = line.split("  ", 1)
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == digest, name
rows = list(csv.DictReader(open("shape.csv")))
obs = list(csv.DictReader(open("data/spectrum.csv")))
assert len(obs) == 395 and len(rows) == 123
res = json.load(open("results.json"))["neighbors-plane-masked"]
for row in rows:
    assert any(
        abs(float(r["wavelength_um"]) - float(row["um"])) < 1.0e-6
        and abs(float(r["flux_ujy"]) - float(row["uJy"])) < 1.0e-4
        for r in obs
    )
for group in ["M", "L", "T"]:
    s = sum(
        ((float(r["uJy"]) - float(r[group])) / float(r["error"])) ** 2 for r in rows
    )
    print(group, round(s, 2))
    assert math.isclose(s, res["all"]["best"][group]["chi"], abs_tol=0.01)
for key in ["old", "new", "all"]:
    assert res[key]["best"]["T"]["type"] == ["T4"]
for season in json.load(open("challenge.json"))["seasons"]:
    r = season["predict"]
    assert r["T"] < min(r["M"], r["L"])
delta = json.load(open("data/pixels.json"))["all baseline"]["delta"]
scores = json.load(open("data/stress.json"))["scores"]
assert [
    sum(v >= delta["125"] - delta["15"] for v in scores[k]) for k in ["125", "15"]
] == [2, 86]
print("All checks passed")
