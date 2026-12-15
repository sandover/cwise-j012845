"""Compare singles and same-distance pairs with measured J, H, W1 and W2 luminosities."""
import csv, hashlib, json, sys
from pathlib import Path
import numpy as np

sheet=Path(sys.argv[1])
assert hashlib.md5(sheet.read_bytes()).hexdigest()=='171cb74c5eaf5b9dfb8d3abddbb30649'
catalog=list(csv.DictReader(sheet.open()))
fields=['J_MKO','H_MKO','W1','W2']
errors=['Jerr_MKO','Herr_MKO','W1err','W2err']

def absolute(r):
    return np.array([float(r[k]) for k in fields])+5*np.log10(float(r['plx_formula']))-10

def eligible(r):
    if not (10<=float(r['sptnum_ir_formula'] or 'nan')<30 and r['ref_spt_ir'] not in ('','null')): return False
    if not all(r['multiplesystem_'+code+'_in_this_table']=='N' for code in ['resolved','unresolved']): return False
    if not (0<float(r['plxerr_formula'] or 'nan')<.1*float(r['plx_formula'] or 'nan')): return False
    return all(0<float(r[k] or 'nan')<.18 for k in errors) and np.isfinite(absolute(r)).all()

rows=[r for r in catalog if eligible(r)]
mags=np.array([absolute(r) for r in rows])
var=np.array([[float(r[k])**2 for k in errors] for r in rows])
plx_var=np.array([(5/np.log(10)*float(r['plxerr_formula'])/float(r['plx_formula']))**2 for r in rows])
spt=np.array([float(r['sptnum_ir_formula']) for r in rows])
L,T=np.where(spt<20)[0],np.where(spt>=20)[0]
def models(a,b=None):
    if b is None:
        return mags[a],var[a],np.zeros_like(mags[a])
    t=1/(1+10**(.4*(mags[b]-mags[a])))
    model=mags[a]+2.5*np.log10(1-t)
    return model,(1-t)**2*var[a]+t**2*var[b],t

def score(a,b,obs,err,floor):
    model,variance,fraction=models(a,b)
    weight=1/(np.array(err)**2+floor**2+variance)
    diff=obs-model
    # A common shift in magnitude cancels. Propagate the parallax contrast
    # through each band's T light fraction and profile the common distance.
    contrast=(plx_var[a]+plx_var[b]) if b is not None else np.zeros(len(a))
    x=weight*fraction
    strength=contrast/(1+contrast*np.sum(x*fraction,axis=1))
    def product(u,v):
        return ((weight*u*v).sum(axis=1)-strength*(x*u).sum(axis=1)*(x*v).sum(axis=1))
    offset=product(diff,1)/product(1,1)
    residual=diff-offset[:,None]
    chi2=product(residual,residual)
    i=chi2.argmin()
    best=[a[i]] if b is None else [a[i],b[i]]
    return dict(count=len(a),best_chi2=float(chi2[i]),below_6=int(sum(chi2<=6)),
                best=[dict(name=rows[j]['name'],type=rows[j]['spt_ir'],absolute=mags[j].tolist()) for j in best],
                distance_pc=10**(1+float(offset[i])/5),t_j_fraction=float(fraction[i,0]) if b is not None else None,
                residuals=(diff[i]-offset[i]).tolist())

def by_name(name):
    r,=[r for r in catalog if r['name']==name]
    return dict(name=name,absolute_j=float(absolute(r)[0]),multiple=r['multiplesystem_unresolved_in_this_table'],
                j=float(r['J_MKO']),parallax=float(r['plx_formula']))

first=by_name('DENIS-P J122813.8-154711')
second=by_name('2MASSI J0415195-093506')
ratio=10**(.4*(first['absolute_j']-second['absolute_j']))
out=dict(illustrative_pair=[first,second],t_j_fraction=ratio/(1+ratio),
         t_j_fraction_if_half_L=ratio/(.5+ratio),ratio_discrepancy=4/ratio)
a=np.repeat(L,len(T))
b=np.tile(T,len(L))
sub=(spt[a]>=15)&(spt[a]<17)&(spt[b]>=27.5)&(spt[b]<=28.5)
frac=models(a[sub],b[sub])[2][:,0]
keep=np.array([r["name"]!="WISE J023318.05+303030.5" for r in rows])[b]
out['L5_to_L6p5_plus_T7p5_to_T8p5']=dict(n=len(frac),t_j_percentage=np.percentile(100*frac,[0,50,100]).tolist())
for name,w,e,floor in [('CatWISE',[17.846,16.564],[1.086/13.3,1.086/13.6],.12),
                       ('DES_neighbors',[18.261,16.580],[.13,.16],.12),
                       ('DES_neighbors_wide_floor',[18.261,16.580],[.13,.16],.20)]:
    obs=np.array([18.625938,18.731653,*w])
    err=np.array([.055604,.151705,*e])
    out[name]={k:score(i,j,obs,err,floor) for k,i,j in
               [('L',L,None),('T',T,None),('L+T',a,b),('without_J0233',a[keep],b[keep]),('restricted_pair',a[sub],b[sub])]}
    for k,r in out[name].items():
        print(name,k,r['count'],round(r['best_chi2'],2),r['below_6'],[q['type'] for q in r['best']],round(r['distance_pc'],1),r['t_j_fraction'])
Path('pairs.json').write_text(json.dumps(out,indent=2)+'\n')
