"""Compare two published SpeX Prism Library indexes with the optical path."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import sys
from zipfile import ZipFile

wheel = Path(sys.argv[1])
sha = hashlib.sha256(wheel.read_bytes()).hexdigest()
assert sha == "398a1ab79c4d25466032c3aad777cc6d1d171dc7ebf17da609296e4dc4ee9d4b"
track = [(22.1874922,-45.0967486),(22.1885805,-45.0967005),(22.190319505,-45.096359591)]


def distance(a, d, ref):
    x, y = map(math.radians, ref)
    s = math.sin((d-y)/2)**2 + math.cos(y)*math.cos(d)*math.sin((a-x)/2)**2
    return math.degrees(2 * math.asin(math.sqrt(s))) * 3600


result = {}
with ZipFile(wheel) as z:
    for name in ("splat/db/source_data.csv", "splat/resources/Spectra/Public/SPEX-PRISM/sources.csv"):
        rows = list(csv.DictReader(io.StringIO(z.read(name).decode("utf-8-sig"), newline=None)))
        matches = []
        for r in rows:
            try:
                a,d = (math.radians(float(r[k])) for k in ("RA","DEC"))
            except ValueError:
                continue
            if math.isfinite(a+d):
                matches.append((min(distance(a,d,ref) for ref in track), r["NAME"]))
        result[name] = dict(rows=len(rows), positions=len(matches), nearest_arcsec_and_name=min(matches))
print(result)
Path(__file__).with_name("matches.json").write_text(json.dumps(result,indent=2)+"\n")
