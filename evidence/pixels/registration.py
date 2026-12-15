"""Check the Gaia registration and target centers against the calibrated detectors."""
import json, re, hashlib
from native import VISTA_REF
from pathlib import Path
import sys
import warnings

from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
import numpy as np

from native import (ORIGIN, REFERENCE, LINE_OFFSET, LINE_RATE, SCALE, register,
                    tangent, stamp, fit)

warnings.simplefilter("ignore", FITSFixedWarning)
cache = Path(sys.argv[1])
stars = json.loads(Path("gaia.json").read_text())
rows = json.loads(Path("calibration.json").read_text())
rows += json.loads(Path("additional.json").read_text())
misses = []
for row in rows:
    if "sha256" in row:
        assert hashlib.sha256((cache / row["path"]).read_bytes()).hexdigest() == row["sha256"]
    with fits.open(cache / row["path"], memmap=False) as hd:
        h = next(i for i in hd if i.data is not None and i.data.ndim == 2)
        if "shift_pixels" in row:
            active = re.fullmatch(r"\[(\d+):\d+,(\d+):\d+\]", h.header["DATASEC"])
            for k in [1, 2]:
                h.header[f"CRPIX{k}"] += int(active[k])-1
                h.header[f"CRPIX{k}"] += row["shift_pixels"][k-1]
        wcs = WCS(h.header).celestial
        mjd = row["mjd"]
        initial = ORIGIN + (LINE_OFFSET + LINE_RATE * ((mjd-REFERENCE)/365.25)) / SCALE
        if row["camera"] == "VISTA":
            initial = VISTA_REF
        width = row["width_pixels"]
        result = register(h.data, wcs, initial, stars, mjd, width, row["camera"])
        shift = np.array(result["median"])
        np.testing.assert_allclose(shift, row["reference"]["median"], atol=.01)
        xy = wcs.all_world2pix(np.atleast_2d(initial + shift / SCALE), 0, quiet=True)[0]
        center = fit(stamp(h.data, xy, 7), width)
        sky = wcs.all_pix2world(np.atleast_2d(xy + center["dxdy"]), 0)[0]
        misses.append(np.linalg.norm(tangent(sky) - shift - row["target_xy_mas"]))
print(len(rows), "frames. Largest shift in center (mas)", max(misses))
assert len(rows) == 36 and max(misses) < .1
