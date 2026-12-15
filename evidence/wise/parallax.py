"""Geocentric annual displacement factors for the WISE sensitivity check."""
from astropy import units as u
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
import numpy as np

a, d = np.deg2rad([22.1885805, -45.0967005])
basis = np.array([[-np.sin(a), np.cos(a), 0],
                  [-np.cos(a)*np.sin(d), -np.sin(a)*np.sin(d), np.cos(d)]])


def factors(mjd):
    earth = get_body_barycentric("earth", Time(mjd, format="mjd"))
    return -(basis @ earth.xyz.to_value(u.au)).T
