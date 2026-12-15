"""Profile the annual displacement in original DECam pixels, without fitting a centroid per frame."""
import json
from pathlib import Path
import sys
import warnings

from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
import numpy as np
from scipy.optimize import minimize

from native import HERE, ORIGIN, SCALE, stamp, tangent, robust
from parallax import refraction_basis


class Exposure:
    def __init__(self,row,scratch,optical):
        path=next(p for p in [scratch/row['path'],optical/row['path']] if p.exists())
        with fits.open(path) as hd:
            h=next(e for e in hd if e.data is not None and e.data.ndim==2)
            w=WCS(h.header).celestial
            raw=np.asarray(row['target_xy_mas'])+row['reference']['median']
            xy=w.all_world2pix(np.atleast_2d(ORIGIN+raw/SCALE),0,quiet=True)[0]
            x,y,z=[a.ravel() for a in stamp(h.data,xy,9)]
        base=np.column_stack((np.ones(len(x)),x,y)); q,_=np.linalg.qr(base)
        region=np.hypot(x,y)>5.
        self.noise=float(robust(z[region]))
        self.raw_origin=raw
        self.u=np.column_stack((x,y))
        self.inv_width=1/np.asarray(row['width_pixels'])
        self.centered=z-q@(q.T@z)
        self.q=q
        raw2=tangent(w.all_pix2world(np.atleast_2d(xy),0)[0])
        matrix=np.column_stack([tangent(w.all_pix2world(np.atleast_2d(xy+u),0)[0])-raw2 for u in np.eye(2)])
        self.inverse=np.linalg.inv(matrix)
        self.registration=np.asarray(row['reference']['median'])
        self.row=row

    def power(self,tangent_position):
        model=self.inverse@(tangent_position+self.registration-self.raw_origin)
        p=np.exp(-.5*np.sum(np.square((self.u-model)*self.inv_width),axis=1))
        p=p-self.q@(self.q.T@p)
        n=float(p@p)
        if n<1e-9:
            return 0.
        return float(max(0,p@self.centered)**2/n/self.noise**2)
