"""Run in an empty output directory with the path to evidence/pixels/xy."""
import csv
import sys
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import get_body_barycentric

root = Path(sys.argv[1])
def read(name):
    with (root / (name+'.csv')).open() as f:
        return list(csv.DictReader(f))

def write(name, rows):
    with open(name+'.csv','w') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

origin = [22.1885805,-45.0967005]
tan = WCS(naxis=2)
tan.wcs.crval = origin
tan.wcs.crpix = [0,0]
tan.wcs.ctype = ['RA---TAN','DEC--TAN']
tan.wcs.cdelt = [1/3600000]*2
refs = {r['source']:r for r in read('references')}
centers = read('centroids')

def gaia(source, t, earth):
    r = refs[source]
    ra, dec, epoch, mua, mud, plx = [float(r[k]) for k in
        'ra_deg dec_deg ref_epoch_jyear pmra_masyr pmdec_masyr parallax_mas'.split()]
    a,d = np.deg2rad([ra,dec])
    sa,sd = np.sin([a,d])
    ca,cd = np.cos([a,d])
    factors = -np.array([[-sa,ca,0],[-ca*sd,-sa*sd,cd]]) @ earth
    shift = np.array([mua,mud])*(t.jyear-epoch) + plx*factors
    return [ra,dec] + shift / [cd,1] / 3600000

def affine(x, truth, keep):
    design = np.column_stack([x, np.ones(len(x))])
    coeff,_,rank,_ = np.linalg.lstsq(design[keep],truth[keep],rcond=None)
    assert rank == 3
    return design @ coeff

corrected, checks, frames = [],[],[]
for f in read('frames'):
    eid = f['exposure']
    group = f['kind'] if f['kind']!='DECam_calibrated' else (
        'DES19' if f['target_pass']=='True' and f['program']=='2012B-0001' else 'weak')
    rows = sorted([r for r in centers if r['exposure']==eid],key=lambda r:r['source']=='target')
    n = int(f['nref'])
    assert len(rows)==n+1 and rows[-1]['source']=='target'
    xy = np.array([[float(r['x']),float(r['y'])] for r in rows])
    w = WCS(fits.Header.fromtextfile(root/'wcs'/(eid+'.hdr')))
    def project(p):
        return tan.all_world2pix(w.all_pix2world(p,1),1)
    anchor = w.all_world2pix([origin],1)[0]
    half = np.eye(2)*0.5
    jac = (project(anchor+half)-project(anchor-half)).T
    base = project([anchor])[0]
    sky = project(xy)
    rect = anchor+(sky-base) @ np.linalg.inv(jac).T
    back = w.all_world2pix(tan.all_pix2world((rect-anchor) @ jac.T+base,1),1)
    err = np.linalg.norm(back-xy,axis=1).max()
    assert err < 0.01, (eid,err)
    for r,p in zip(rows,rect):
        corrected.append(dict(exposure=eid,detector=f['detector'],source=r['source'],role=r['role'],
            x=r['x'],y=r['y'],x_rect=p[0],y_rect=p[1]))
    t = Time(float(f['mjd_utc']),format='mjd',scale='utc')
    earth = get_body_barycentric('earth',t).xyz.to_value('au')
    truth = tan.all_world2pix([gaia(r['source'],t,earth) for r in rows[:-1]],1)
    def fit(keep):
        return {'raw_affine':affine(xy-anchor,truth,keep),
                'rect_affine':affine(rect-anchor,truth,keep),
                'header_shift':sky+np.median(truth[keep]-sky[keep],axis=0)}
    ids = np.arange(n)
    full = fit(ids)
    frame = dict(exposure=eid,group=group,anchor_x=anchor[0],anchor_y=anchor[1],
                 max_roundtrip_pix=err,target_affine_vs_shift_mas=np.linalg.norm(
                     full['rect_affine'][-1]-full['header_shift'][-1]))
    trials = []
    for i in ids:
        pred = fit(ids[ids!=i])
        trial = dict(exposure=eid,group=group,source=rows[i]['source'])
        for method,p in pred.items():
            trial[method] = np.linalg.norm(p[i]-truth[i])
            trial[method+'_target_change'] = np.linalg.norm(p[-1]-full[method][-1])
        trials.append(trial)
    checks.extend(trials)
    for method in full:
        frame[method] = np.median([r[method] for r in trials])
    frames.append(frame)
write('rectified',corrected)
write('held_out',checks)
write('diagnostics',frames)
print('max inverse error (pix)',max(r['max_roundtrip_pix'] for r in frames))
for g in sorted(set(r['group'] for r in frames)):
    fs = [r for r in frames if r['group']==g]
    cs = [r for r in checks if r['group']==g]
    print(g,len(fs),len(cs),'median target difference',np.median([r['target_affine_vs_shift_mas'] for r in fs]))
    for k in full:
        print(k,'median, p90, median target change, wins vs raw',np.percentile([r[k] for r in cs],[50,90]),
              np.median([r[k+'_target_change'] for r in cs]),sum(int(r[k]<r['raw_affine']) for r in fs))
