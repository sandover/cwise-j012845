"""Replay CatWISE-neighbor fits from the 409 IRSA cutouts."""
import csv
import gzip
import hashlib
import json
import sys
import warnings
from pathlib import Path

from astropy.wcs import FITSFixedWarning
import numpy as np
from fit_epsf import fit_cutout, write_rows


def neighbors(path,exclude):
    with path.open() as f:
        result=[]
        for r in csv.DictReader(f):
            if r['source_name']==exclude or not r['w2mpro'] or not r['w2snr']:
                continue
            if float(r['w2snr'])<4 or float(r['w2mpro'])>18.0:
                continue
            coords=[float(r[k]) for k in ('ra_pm','dec_pm','pmra','pmdec')]
            pm_error=np.hypot(float(r['sigpmra']),float(r['sigpmdec']))
            if np.hypot(*coords[2:])<4*pm_error:
                coords[2:]=[0,0]
            result.append((r['source_name'],[57170,*coords],float(r['w2mpro'])))
        return result


warnings.simplefilter("ignore", FITSFixedWarning)
root = Path(__file__).resolve().parent
anchor = json.loads((root.parent / "wise/anchor.json").read_text())
origin = np.array([22.1885805, -45.0967005])
scale = 3600 * np.array([np.cos(np.deg2rad(origin[1])), 1])
position = origin + np.array(anchor["fit_position_arcsec_relative_to_catwise"]) / scale
track = [57170, *position, *anchor["pm_arcsec_per_year"]]
field = neighbors(root / "neighbors.csv", "J012845.26-450548.0")
if __name__ == "__main__":
    folder = Path(sys.argv[1])
    reference = {}
    for name in ("spx-per-image", "measurements"):
        with gzip.open(root.parents[1] / "data" / (name + ".csv.gz"), "rt") as handle:
            for row in csv.DictReader(handle):
                reference.setdefault(row["filename"], []).append(row)
    measured = []
    with (root / "cutouts.csv").open() as manifest:
        for row in csv.DictReader(manifest):
            f = folder / row["filename"]
            if not f.exists():
                continue
            if hashlib.sha256(f.read_bytes()).hexdigest() != row["sha256"]:
                raise ValueError(f"Changed input {f.name}")
            fits = list(fit_cutout(f, track, field, detectors=range(1, 7)))
            def key(r):
                return (r["mode"], int(r["east_arcsec"]), int(r["north_arcsec"]))
            expected = {key(r): r for r in reference[f.name]}
            if {key(v) for v in fits} != set(expected):
                raise ValueError(f"Selection differs for {f.name}")
            for v in fits:
                for column in ("flux_ujy", "error_ujy", "wavelength_um"):
                    np.testing.assert_allclose(v[column], float(expected[key(v)][column]),
                                               atol=.00002, rtol=0)
            measured.extend(fits)
    n = len({r["filename"] for r in measured})
    print(f"Matched {n} of {len(reference)} files")
    if n == 0 or (n < len(reference) and "--subset" not in sys.argv):
        raise SystemExit("Incomplete input. Use --subset for a partial check.")
    write_rows(Path(sys.argv[2]), measured)
