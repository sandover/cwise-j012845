"""Check both parallax solutions and all published acquisition forecasts offline."""
import csv
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent


def main():
    with (HERE.parent / "data" / "forecast.csv").open(newline="") as stream:
        forecasts = list(csv.DictReader(stream))
    visits = sorted({r["utc"] for r in forecasts})
    if len(visits) != 5:
        raise ValueError("Expected five planned visits")
    factors = []
    for utc in visits:
        run = subprocess.check_output([sys.executable, "-I", str(HERE / "replay.py"), "--utc", utc])
        solution = json.loads(run)
        if (solution["positions"], solution["utc_nights"]) != (21, 20):
            raise ValueError("Unexpected sample size")
        for model, expected in [("gaussian_calibration", [83.6947, 33.5600]),
                                ("free_calibration", [79.7960, 38.8885])]:
            fit = solution["fits"][model]
            np.testing.assert_allclose([fit["parallax_mas"], fit["sigma_parallax_mas"]],
                                       expected, atol=0.02, rtol=0)
        prediction = solution["fits"]["gaussian_calibration"]["forecast"]
        rows = sorted((r for r in forecasts if r["utc"] == utc), key=lambda r: float(r["plx_mas"]))
        factors.append(solution["forecast_parallax_factors"])
        for key, row in zip(["15_mas", "fitted", "125_mas"], rows, strict=True):
            np.testing.assert_allclose(prediction[key]["parallax_mas"], float(row["plx_mas"]), atol=0.02)
            np.testing.assert_allclose(prediction[key]["ra_dec_deg"],
                                       [float(row["ra_deg"]), float(row["dec_deg"])], rtol=0, atol=3e-7)
            np.testing.assert_allclose(factors[-1], [float(row["east_factor"]), float(row["north_factor"])],
                                       atol=1e-5)
    print(f"Both solutions and {len(forecasts)} forecasts agree")
    # Project out independent offsets and slopes for the two sky coordinates.
    from astropy.time import Time
    for start in (0, 1):
        dates = Time(visits[start:]).jyear
        design = np.column_stack((np.ones(len(dates)), dates - dates.mean()))
        annual = np.array(factors[start:])
        residual = annual - design @ np.linalg.lstsq(design, annual, rcond=None)[0]
        print(f"{len(dates)} visits at 10 mas per axis: nominal parallax error "
              f"{10 / np.linalg.norm(residual):.2f} mas")


if __name__ == "__main__":
    main()
