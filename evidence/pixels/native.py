"""Remeasure J012845 in native pixels and simulate faint-source centroid errors."""
from datetime import datetime
import json
from pathlib import Path
import sys
import warnings

from astropy.io import fits
from astropy.io.votable import parse
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
import numpy as np
from scipy.optimize import least_squares

HERE=Path(__file__).resolve().parent
from parallax import ARCSEC, ORIGIN, factors

SCALE=ARCSEC*1000
REFERENCE=57170.
LINE_OFFSET=np.array([-362.09036,312.41437])
LINE_RATE=np.array([404.66171,90.32768])
VISTA_REF=np.array([22.187491,-45.09675])
RNG=np.random.default_rng(1556)


def tangent(sky):
    return (np.asarray(sky)-ORIGIN)*SCALE


def robust(x):
    return 1.4826*np.median(np.abs(x-np.median(x,axis=0)),axis=0)


def stamp(image,xy,r):
    c=np.rint(xy).astype(int)
    x,y=c
    h,w=image.shape
    if x-r<0 or y-r<0 or x+r>=w or y+r>=h:
        return None
    yy,xx=np.mgrid[y-r:y+r+1,x-r:x+r+1]
    z=image[yy,xx].astype(float)
    if not np.all(np.isfinite(z)):
        return None
    return xx-xy[0],yy-xy[1],z


def fit(box,width,amplitude=None,dxy=None):
    if box is None:
        return None
    x,y,z=[a.ravel() for a in box]
    def psf(dx,dy):
        return np.exp(-.5*(((x-dx)/width[0])**2+((y-dy)/width[1])**2))
    if amplitude is not None:
        z=z+amplitude*psf(*dxy)
    radius=np.hypot(x,y)
    side=radius>3.3*max(width)
    noise=robust(z[side])
    if not noise>0:
        return None
    background=np.median(z[side]); z=z-background
    base=np.column_stack([np.ones(len(x)),x,y])
    mat=np.column_stack([psf(0,0),base]); inv=np.linalg.pinv(mat)
    f=inv@z
    err=noise*np.linalg.norm(inv[0]); snr=f[0]/err
    def residual(p):
        return (p[0]*psf(*p[1:3])+base@p[3:]-z)/noise
    p=least_squares(residual,[max(f[0],noise*.01),0.,0.,*f[1:]],
                    bounds=([0.,-2.5,-2.5,*([-np.inf]*3)],[np.inf,2.5,2.5,*([np.inf]*3)]),max_nfev=30)
    curvature=np.linalg.pinv(p.jac.T@p.jac)
    return dict(dxdy=p.x[1:3],sigma=np.sqrt(np.abs(np.diag(curvature)[1:3])),snr=float(snr),
                free_snr=float(p.x[0]/max(err,1e-15)),height=float(p.x[0]),noise=float(noise))


def to_year(mjd):
    return float(Time(mjd,format='mjd').jyear)


def make_catalog(source):
    t=parse(source/'J012845-gaia-wide.xml').get_first_table().to_table(use_names_over_ids=True)
    return [dict(id=str(r['source_id']),sky=[float(r['ra']),float(r['dec'])],pm=[float(r['pmra']),float(r['pmdec'])],
                 epoch=float(r['ref_epoch']),mag=float(r['phot_g_mean_mag']),color=float(r['bp_rp']),
                 parallax=float(r['parallax'])) for r in t if all(not np.ma.is_masked(r[k]) for k in
                   ['pmra','pmdec','parallax','ruwe','phot_g_mean_mag','bp_rp']) and 12<float(r['phot_g_mean_mag'])<19.6
                     and float(r['ruwe'])<1.5]


def register(image,wcs,anchor,stars,mjd,width,camera):
    a=wcs.all_world2pix(np.atleast_2d(anchor),0,quiet=True)[0]
    year=to_year(mjd)
    annual=factors([mjd])[0]
    refs=[]
    width=np.asarray(width)
    for g in stars:
        t=tangent(g['sky'])+np.asarray(g['pm'])*(year-g['epoch'])+g['parallax']*annual
        if not 3500<np.linalg.norm(t-tangent(anchor))<185000:
            continue
        px=wcs.all_world2pix(np.atleast_2d(ORIGIN+t/SCALE),0,quiet=True)[0]
        model=fit(stamp(image,px,7),width)
        if model is None or model['free_snr']<10 or np.linalg.norm(model['sigma'])>.38:
            continue
        obs=tangent(wcs.all_pix2world(np.atleast_2d(px+model['dxdy']),0)[0])
        v=obs-t
        if np.linalg.norm(v)<1000:
            refs.append(dict(id=g['id'],actual=t.tolist(),raw_deviation_mas=v.tolist(),color=g['color'],mag=g['mag']))
    if len(refs)<4:
        return None
    values=np.asarray([s['raw_deviation_mas'] for s in refs])
    good=np.linalg.norm(values-np.median(values,axis=0),axis=1)<max(100,3.5*np.linalg.norm(robust(values)))
    refs=[s for s,q in zip(refs,good) if q]
    values=values[good]
    if len(refs)<4:
        return None
    u=(np.asarray([s['actual'] for s in refs])-tangent(anchor))/100000
    reg=np.median(values,axis=0)
    X=np.column_stack((np.ones(len(values)),u))
    affine=np.linalg.lstsq(X,values,rcond=None)[0][0] if len(values)>6 else reg
    near=np.argsort(np.linalg.norm(u,axis=1))[:min(6,len(u))]
    neighbors=np.median(values[near],axis=0)
    jack=np.asarray([np.median(values[np.arange(len(values))!=i],axis=0) for i in range(len(values))])
    controls=values-reg
    error=max(12.,float(np.max(robust(jack))),float(np.max(robust(controls)))/np.sqrt(len(values)))
    return dict(median=reg.tolist(),nearby=neighbors.tolist(),affine=affine.tolist(),error=error,
                controls=refs,reference_scatter=robust(controls).tolist())
