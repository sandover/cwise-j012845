"""Measure all WISE images on a common tangent plane in arcseconds."""

import numpy as np
import csv, sys, warnings
from pathlib import Path
from scipy.ndimage import map_coordinates, gaussian_filter
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

warnings.filterwarnings("ignore", category=FITSFixedWarning)
cache = Path(sys.argv[1])
a = np.array([22.1885805, -45.0967005])
scale = 3600 * np.array([np.cos(np.deg2rad(a[1])), 1])
y, x = np.mgrid[-60:61, -60:61]
sky = a + np.c_[x.ravel(), y.ravel()] / scale


def stack(r):
    with fits.open(cache / r["file"]) as h:
        head = h[0].header
        if "RADECSYS" in head and "RADESYS" not in head:
            head["RADESYS"] = head.pop("RADECSYS")
        w = WCS(head).celestial
        image = h[0].data.astype(float)
        img = (image - np.nanmedian(image)) * 10 ** (0.4 * (22.5 - head["MAGZP"]))
        if min(img.shape) < 18:
            return None
        good = np.isfinite(img)
        if good.mean() < 0.5:
            return None
        width = [0, 0.96, 1.0, 1.05, 0.94][int(r["band"])]
        clean = np.where(good, img, 0.0)

        def smooth(s):
            weight = gaussian_filter(good.astype(float), s)
            return gaussian_filter(clean, s) / np.maximum(weight, 0.01), weight

        narrow, weight = smooth(width)
        wide, cov = smooth(width * 3)
        z = narrow - wide
        z[(weight < 0.70) | (cov < 0.70)] = np.nan
        z -= np.nanmedian(z)
        noise = 1.4826 * np.nanmedian(abs(z))
        if not noise > 0:
            return None
        px = w.all_world2pix(sky, 0, quiet=True)
        vals = map_coordinates(np.nan_to_num(z), px.T[::-1], order=3, cval=0.0).reshape(
            x.shape
        )
        use = map_coordinates(
            np.isfinite(z).astype(float), px.T[::-1], order=1, cval=0.0
        ).reshape(x.shape)
        vals[use < 0.99] = np.nan
        return noise, vals.astype("f4")


for i, r in enumerate(csv.DictReader(open("forecast.csv"))):
    out = cache / (r["file"] + ".weighted.npz")
    if out.exists() or not (cache / r["file"]).exists():
        continue
    try:
        result = stack(r)
        if result is None:
            print("bad", i)
            continue
        np.savez(out, noise=result[0], image=result[1])
    except Exception as e:
        print(i, str(e), flush=True)
