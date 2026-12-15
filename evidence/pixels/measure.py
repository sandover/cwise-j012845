"""Check the 2MASS pixels and measure distances to the 2011 VISTA product edges."""
from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import numpy as np

HERE = Path(__file__).resolve().parent.parent / "infrared"
from parallax import ARCSEC, ORIGIN, REF, factors

CACHE = Path(sys.argv[1])
archive = json.loads((HERE / "inventory.json").read_text())
forecast = json.loads((HERE / "forecast.json").read_text())


def sky(mjd, parallax):
    c = np.array(forecast["fixed_parallax_coefficients"][str(parallax)])
    xy = c[:2] + c[2:4] * (mjd - REF) / 365.25 + parallax * factors(mjd)
    return ORIGIN + xy / (ARCSEC * 1000)


def aperture(data, x, y, radius=4):
    left, bottom = int(x) - 13, int(y) - 13
    right, top = left + 27, bottom + 27
    if left < 0 or bottom < 0 or right > data.shape[1] or top > data.shape[0]:
        return np.nan
    yy, xx = np.mgrid[bottom:top, left:right]
    counts = data[bottom:top, left:right]
    dist = np.hypot(xx - x, yy - y)
    annulus = counts[(dist >= 7) & (dist <= 12)]
    # Average a 9 by 9 grid inside each boundary pixel to reduce pixel-phase effects.
    weight = np.zeros_like(counts, dtype=float)
    for dx in np.linspace(-4 / 9, 4 / 9, 9):
        for dy in np.linspace(-4 / 9, 4 / 9, 9):
            weight += np.hypot(xx + dx - x, yy + dy - y) <= radius
    weight /= 81
    return float(np.sum((counts - np.median(annulus)) * weight))


def atlas(row):
    url = row["access_url"]
    path = CACHE / url.rsplit("/", 1)[-1]
    with fits.open(path) as hdus:
        header = hdus[0].header
        data = hdus[0].data
        wcs = WCS(header).celestial
        stamp = datetime.strptime(f'{header["UT_DATE"]:06} {header["UT"]}', "%y%m%d %H:%M:%S.%f")
        utc = Time(stamp)
        coords = [sky(utc.mjd, p) for p in (15, 125)]
        pixels = [wcs.world_to_pixel_values(*xy) for xy in coords]
        output = dict(obs_id=row["obs_id"], image_url=url, sha256=sha256(path.read_bytes()).hexdigest(),
                      utc=utc.isot, mjd=utc.mjd, band=row["energy_bandpassname"],
                      position_deg=[xy.tolist() for xy in coords], pixels=[list(map(float, p)) for p in pixels])
        x, y = pixels[0]
        measured = [aperture(data, *p) for p in pixels]
        if not np.all(np.isfinite(measured)):
            return output | dict(used=False, reason="Aperture or background annulus crosses the image edge.")
        samples = np.array([aperture(data, x + dx, y + dy)
                            for dx in range(-96, 97, 12) for dy in range(-96, 97, 12)
                            if max(abs(dx), abs(dy)) > 12])
        samples = samples[np.isfinite(samples)]
        background = np.median(samples)
        sigma = 1.4826 * np.median(abs(samples - background))
        magzp = header["MAGZP"]
        bright = np.array(measured) - background
        m5 = magzp - 2.5 * np.log10(5 * sigma / .95)
        # These apertures characterize noise and do not assume independent image pixels.
        return output | dict(used=True, flux_dn=bright.tolist(), noise_dn=sigma, local_apertures=len(samples),
                             snr=(bright / sigma).tolist(), flux5_dn=5 * sigma, magzp=magzp,
                             limit_mag_vega=m5, local_aperture_percentile=[float(np.mean(samples <= v)) for v in measured])


def edge_margin(region, position):
    pieces = re.findall(r"POLYGON(?: J2000| ICRS)? ([^A-Z()]+)", region)
    margins = []
    for piece in pieces:
        polygon = np.array(piece.split(), dtype=float).reshape(-1, 2)
        delta = (polygon - position) * ARCSEC
        roll = np.roll(delta, 1, axis=0)
        seg = delta - roll
        cross = delta[:, 0] * roll[:, 1] - delta[:, 1] * roll[:, 0]
        inside = np.all(cross >= 0) or np.all(cross <= 0)
        closest = roll - seg * np.clip(np.sum(roll * seg, axis=1) / np.sum(seg**2, axis=1), -1, 0)[:, None]
        distance = float(np.min(np.linalg.norm(closest, axis=1)))
        margins.append(distance if inside else -distance)
    return max(margins) if margins else None


def main():
    images = [atlas(r) for r in archive["twomass_allsky"]["rows"] if r["access_url"].endswith(".fits.gz")]
    combined = {}
    for band in ("J", "H", "K"):
        rows = [r for r in images if r["band"] == band and r["used"]]
        scale = np.array([10**(-.4 * r["magzp"]) for r in rows])
        noise = scale * np.array([r["noise_dn"] for r in rows])
        flux = scale[:, None] * np.array([r["flux_dn"] for r in rows])
        mean = np.average(flux, axis=0, weights=noise**-2)
        sigma = np.sum(noise**-2)**-.5
        combined[band] = dict(snr=(mean / sigma).tolist(), limit_mag_vega=-2.5 * np.log10(5 * sigma / .95))
    eso = []
    for row in archive["eso-2011-reduced"]["rows"]:
        mjd = float(row["t_min"])
        signed_margin = [edge_margin(row["s_region"], sky(mjd, p)) for p in (15, 125)]
        eso.append(dict(eso_id=row["obs_publisher_did"], obs_id=row["obs_id"], mjd=mjd,
                        signed_distance_to_footprint_arcsec=signed_margin))
    result = dict(atlas=images, atlas_combined=combined, eso_2011=eso)
    (HERE / "measurements.json").write_text(json.dumps(result, indent=2) + "\n")
    for row in images:
        print(row["utc"], row["band"], row.get("snr"), row.get("limit_mag_vega"), row.get("reason", ""))
    print("Closest 2011 ESO margins", sorted((r["signed_distance_to_footprint_arcsec"][0], r["eso_id"]) for r in eso if r["signed_distance_to_footprint_arcsec"][0] is not None)[-5:])


if __name__ == "__main__":
    main()
