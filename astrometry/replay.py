"""Fit reduced positions and forecast the source position in ICRS axes."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

ORIGIN = np.array([22.1885805, -45.0967005])
RA, DEC = np.deg2rad(ORIGIN)
REFERENCE_MJD = 57170.0
MAS_PER_DEG = 3_600_000 * np.array([np.cos(DEC), 1.0])
CTIO = EarthLocation.from_geodetic(-70.8065 * u.deg, -30.1690 * u.deg, 2215 * u.m)
EAST_NORTH = np.array([
    [-np.sin(RA), np.cos(RA), 0],
    [-np.cos(RA) * np.sin(DEC), -np.sin(RA) * np.sin(DEC), np.cos(DEC)],
])
CALIBRATION_SIGMA = np.array([45, 45, 40, 40, 40, 40])
DEFAULT_FORECAST = "2026-12-19T01:00:00"
iers.conf.auto_download = False


def annual_factors(time):
    earth = get_body_barycentric("earth", time, ephemeris="builtin")
    return -earth.xyz.to_value(u.au).T @ EAST_NORTH.T


def refraction_vectors(mjd):
    time = Time(mjd, format="mjd", scale="utc", location=CTIO)
    hour_angle = time.sidereal_time("apparent").radian - RA
    latitude = CTIO.lat.radian
    sin_altitude = (
        np.sin(latitude) * np.sin(DEC)
        + np.cos(latitude) * np.cos(DEC) * np.cos(hour_angle)
    )
    east = np.cos(latitude) * np.sin(hour_angle)
    north = (
        np.sin(latitude) * np.cos(DEC)
        - np.cos(latitude) * np.sin(DEC) * np.cos(hour_angle)
    )
    return np.column_stack((east, north)) / sin_altitude[:, None]


def design(mjd, band, annual):
    dt = (mjd - REFERENCE_MJD) / 365.25
    offsets = np.column_stack((np.ones(len(dt)), dt, band == "J", band == "Y"))
    refraction = refraction_vectors(mjd)
    return np.column_stack((
        np.kron(offsets, np.eye(2)),
        (refraction * (band == "Y")[:, None]).ravel(),
        (refraction * (band == "z")[:, None]).ravel(),
        annual.ravel(),
    ))


def fit(matrix, positions, errors, regularize, fixed_parallax=None):
    weighted = matrix / errors[:, None]
    target = positions / errors
    if regularize:
        calibration = np.eye(matrix.shape[1])[4:10] / CALIBRATION_SIGMA[:, None]
        weighted = np.vstack((weighted, calibration))
        target = np.concatenate((target, np.zeros(len(calibration))))
    if fixed_parallax is not None:
        target = target - fixed_parallax * weighted[:, -1]
        weighted = weighted[:, :-1]
    values, _, rank, _ = np.linalg.lstsq(weighted, target, rcond=None)
    if rank != weighted.shape[1]:
        raise ValueError("The astrometric design matrix is rank deficient")
    covariance = np.linalg.inv(weighted.T @ weighted)
    return values, covariance


def forecast(time, fit_data, regularize, fixed_parallax=None):
    values, covariance = fit(*fit_data, regularize, fixed_parallax)
    dt = (time.mjd - REFERENCE_MJD) / 365.25
    motion = np.column_stack((np.eye(2), dt * np.eye(2), np.zeros((2, 6))))
    factors = annual_factors(time)
    if fixed_parallax is None:
        prediction = np.column_stack((motion, factors))
        xy = prediction @ values
        parallax = values[-1]
    else:
        prediction = motion
        xy = prediction @ values + factors * fixed_parallax
        parallax = fixed_parallax
    forecast_covariance = prediction @ covariance @ prediction.T
    return {
        "parallax_mas": parallax,
        "ra_dec_deg": (ORIGIN + xy / MAS_PER_DEG).tolist(),
        "sigma_east_north_mas": np.sqrt(forecast_covariance.diagonal()).tolist(),
        "covariance_mas2": forecast_covariance.tolist(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--utc", default=DEFAULT_FORECAST, help="forecast UTC timestamp")
    args = parser.parse_args()
    time = Time(args.utc, scale="utc")
    with Path(__file__).with_name("positions.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))

    def numeric(*fields):
        return np.array([[float(row[field]) for field in fields] for row in rows])

    mjd = numeric("mjd_utc").ravel()
    filters = np.array([row["band"] for row in rows])
    annual = numeric("parallax_east", "parallax_north")
    calculated = annual_factors(Time(mjd, format="mjd", scale="utc"))
    max_factor_difference = np.max(np.abs(annual - calculated))
    if max_factor_difference > 0.001:
        raise ValueError(f"Unexpected parallax factor difference {max_factor_difference:.6f}")
    fit_data = (
        design(mjd, filters, annual),
        numeric("east_mas", "north_mas").ravel(),
        numeric("sigma_east_mas", "sigma_north_mas").ravel(),
    )
    result = {
        "positions": len(rows),
        "utc_nights": len(set(mjd.astype(int))),
        "max_abs_parallax_factor_difference": max_factor_difference,
        "forecast_utc": time.isot,
        "forecast_parallax_factors": annual_factors(time).tolist(),
        "fits": {},
    }
    for label, regularize in (("gaussian_calibration", True), ("free_calibration", False)):
        values, covariance = fit(*fit_data, regularize)
        result["fits"][label] = {
            "parallax_mas": values[-1],
            "sigma_parallax_mas": np.sqrt(covariance[-1, -1]),
            "motion_east_north_mas_per_year": values[2:4].tolist(),
            "forecast": {
                case: forecast(time, fit_data, regularize, fixed_parallax)
                for case, fixed_parallax in (("fitted", None), ("15_mas", 15), ("125_mas", 125))
            },
        }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
