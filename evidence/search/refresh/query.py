"""Snapshot cone checks. Public services can return different results later."""
from pathlib import Path
from urllib.parse import urlencode
import subprocess

out = Path(__file__).resolve().parent
adql = """SELECT TOP 100 main_id,ra,dec,otype,sp_type,pmra,pmdec
FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',22.190319505,-45.096359591,0.0083333333))"""
tap = urlencode(dict(request="doQuery", lang="adql", format="csv", query=adql))
params = {"-c":"22.190319505 -45.096359591","-c.rs":"20","-out.max":"100","-out.add":"_r,_RAJ,_DEJ"}
urls = {
    "simbad.csv":"https://simbad.cfa.harvard.edu/simbad/sim-tap/sync?" + tap,
}
for table in ("II/365", "II/371", "II/367", "II/328", "I/355/gaiadr3"):
    name = table.replace("/", "-") + ".tsv"
    urls[name] = "https://vizier.idia.ac.za/viz-bin/asu-tsv?" + urlencode(dict(params, **{"-source": table}))
for name, url in urls.items():
    if (out / name).exists():
        continue
    response = subprocess.run(["curl", "-fsSL", "--max-time", "20", url],capture_output=True)
    if response.returncode or (name.endswith(".tsv") and b"VizieR" not in response.stdout):
        raise RuntimeError((name, response.stderr.decode()))
    (out / name).write_bytes(response.stdout)
    print(name,len(response.stdout),flush=True)
