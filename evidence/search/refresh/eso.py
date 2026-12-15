"""Request ESO reduced spectroscopy metadata in a two-arcminute box of the track."""
from urllib.parse import urlencode
from pathlib import Path
import subprocess

query = """SELECT TOP 100 obs_collection, instrument_name, obs_publisher_did, s_ra, s_dec, t_min, dataproduct_type
FROM ivoa.ObsCore
WHERE dataproduct_type IN ('spectrum', 'cube')
AND s_ra BETWEEN 22.1667 AND 22.21395 AND s_dec BETWEEN -45.11303 AND -45.07969"""
url = "https://archive.eso.org/tap_obs/sync?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))
data = subprocess.check_output(["curl", "-fsSL", "--max-time", "35", url])
if b"obs_collection" not in data.lower():
    raise ValueError("Unexpected response")
Path(__file__).with_name("eso.csv").write_bytes(data)
print(data[:350])
