"""Fit the annual displacement, then estimate the leverage of new observing seasons."""
from datetime import date,timedelta
import json
from pathlib import Path
import sys

import astropy.units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body_barycentric, get_sun
from astropy.time import Time
from astropy.utils import iers
import numpy as np

ORIGIN=np.array([22.1885805,-45.0967005])
ARCSEC=np.array([np.cos(np.deg2rad(ORIGIN[1])),1])*3600
A,D=np.deg2rad(ORIGIN)
BASIS=np.array([[-np.sin(A),np.cos(A),0],
                [-np.cos(A)*np.sin(D),-np.sin(A)*np.sin(D),np.cos(D)]])
SITE=EarthLocation.from_geodetic(-70.8065*u.deg,-30.1690*u.deg,2215*u.m)
SKY=SkyCoord(*ORIGIN,unit='deg')
REF=57170.
iers.conf.auto_download=False

def factors(mjd):
    t=Time(mjd,format='mjd')
    return -(BASIS@get_body_barycentric('earth',t).xyz.to_value(u.au)).T

def refraction_basis(mjd):
    t=Time(mjd,format='mjd',location=SITE)
    ha=t.sidereal_time('apparent').radian-A
    lat=SITE.lat.radian
    sin_alt=np.sin(lat)*np.sin(D)+np.cos(lat)*np.cos(D)*np.cos(ha)
    east=np.cos(lat)*np.sin(ha)
    north=np.sin(lat)*np.cos(D)-np.cos(lat)*np.sin(D)*np.cos(ha)
    return np.column_stack((east/sin_alt,north/sin_alt))
