import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["VECLIB_MAXIMUM_THREADS"]="1"
"""Recalculate the local midpoint test in Table A1, from fitted minima."""
from collections import defaultdict
import csv
from pathlib import Path
from statistics import median


def read_times(path):
    times = {}
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            key = (int(row["sector"]), int(row["cycle"]), row["eclipse"])
            if key in times or key[2] not in ("primary", "secondary"):
                raise ValueError(f"Check entry {key}")
            times[key] = float(row["btjd_tdb"])
    return times


def offsets(times):
    # Never join across sectors, even if the cycle numbers coincide.
    by_sector = defaultdict(list)
    for (sector, cycle, kind), middle in sorted(times.items()):
        if kind != "secondary":
            continue
        left = times.get((sector, cycle, "primary"))
        right = times.get((sector, cycle + 1, "primary"))
        if left is None or right is None:
            continue
        if not left < middle < right:
            raise ValueError(f"Check eclipse order at {sector}, {cycle}")
        by_sector[sector].append(1440 * (middle - (left + right) / 2))
    return by_sector


if __name__ == "__main__":
    times = read_times(Path(__file__).with_name("tess-minima.csv"))
    groups = offsets(times)
    counts = {s: len(vals) for s, vals in groups.items()}
    if len(times) != 61 or counts != {18: 6, 58: 8, 85: 6, 86: 2}:
        raise ValueError("The numbers of events or complete triplets differ from Table A1")
    print("Sector    Triplets    Median offset (min)")
    for s, vals in sorted(groups.items()):
        print(f"{s:6}    {len(vals):8}    {median(vals):+8.2f}")
    change = median(groups[86]) - median(groups[18])
    print(f"Change from sector 18 to 86: {change:+.1f} min")
    if round(change, 1) != -79.1:
        raise ValueError("The change differs from the published comparison")

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import erf
from scipy.optimize import least_squares
# Frozen HJD predictor used for window placement, distinct from Table 2.
def prediction(k, j):
    u = 0.9257560873303782 + (k + j * 0.5124295284064097) * 2.7245022028242722
    return 2000.0 + u / (1.0 + 0.03286165171703937 * j / 1000.0) + 0.0008

def fit(t,y,model='gaussian',win=.24):
 sel=abs(t)<win
 x=t[sel];f=y[sel]
 if len(x)<11 or min(x)>-.17 or max(x)<.17:return
 Y=f/np.median(f);cad=np.median(np.diff(x))
 def fun(q):
  c,w,a,b,s=q
  d=x-c
  A=d+cad/2;B=d-cad/2
  if model=='gaussian':
   h=(erf(A/(w*2**.5))-erf(B/(w*2**.5)))*w*np.sqrt(np.pi/2)/cad
  else:
   h=w*(np.tanh(A/w)-np.tanh(B/w))/cad
  return Y-b-s*x+a*h
 ans=least_squares(fun,[0,.047,.09,1,0],bounds=([-.105,.01,.001,.65,-1],[.105,.12,.65,1.35,1]),loss='soft_l1',f_scale=.008)
 c,w,a,b,s=ans.x
 rms=np.median(abs(ans.fun))
 # Require data on both flanks, central coverage, no solution stuck at a boundary
 ok=(sum(abs(x-c)<.06)>=4 and sum(x<c-.09)>=2 and sum(x>c+.09)>=2 and abs(c)<.10 and .012<w<.115 and .012<a<.64 and rms<.05 and a>3*rms)
 return c,w,a,rms,len(x),ok

def run(directory):
    times = read_times(Path(__file__).with_name("tess-minima.csv"))
    if len(times) != 61:
        raise ValueError("Expected 61 timings in Table A1")
    Y, X = np.indices((9, 9))
    sky_mask = np.hypot(X - 4, Y - 4) >= 3.5
    output = {"original": {}, "target": {}}
    print("sector,centre,primary_pct,secondary_pct")
    for s in (18, 58, 85, 86):

        a=np.load(directory/f"sector{s}.npz")
        t=a["btjd"]
        for name in output:
            flux=a[name]
            depths = [[], []]
            for key, published in times.items():
                sector, k, eclipse = key
                if s != sector:
                    continue
                j = int(eclipse == "secondary")
                predicted = prediction(k, j)
                q = fit(t - predicted, flux)
                if q is None or not q[-1]:
                    raise ValueError(f"Event no longer passes cuts: {key}")
                observed = predicted + q[0]
                if name == "original" and abs(observed - published) > 0.00000051:
                    raise ValueError(f"Check fit against Table A1: {key}")
                output[name][key] = observed
                depths[j].append(100 * q[2])
            print(f"{s},{name},{np.median(depths[0]):.2f},{np.median(depths[1]):.2f}")
    for name, events in output.items():
        by_sector = offsets(events)
        if sum(map(len, by_sector.values())) != 22:
            raise ValueError("Expected 22 complete triplets")
        advance = np.median(by_sector[18]) - np.median(by_sector[86])
        print(f"{name} advance (min) = {advance:.1f}")


run(Path('.'))
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy import units
from astropy.utils import iers
iers.conf.auto_download=False
import numpy as np
from scipy.optimize import least_squares
t,y,night,band,group=np.loadtxt('ztf.csv',delimiter=',',skiprows=1,unpack=True)
band=band.astype(int)
dates,index,count=np.unique(night,return_inverse=True,return_counts=True)
print('ZTF g/r, dates',np.bincount(band),len(dates))
wt=count[index]**-.5
def wrap(x,p):return (x+p/2)%p-p/2
def model(params,mode):
    epoch,period,phase=params[:3]
    drift=params[3] if mode=='drift' else 0
    x=t-epoch
    if mode=='quadratic':x=x-params[3]*(t/1000)**2
    offset,a,w,b,v=params[-10:].reshape(2,5)[band].T
    return offset+a*np.exp(-.5*(wrap(x,period)/w)**2)+b*np.exp(-.5*(wrap(x-phase*period-drift*t/1000,period)/v)**2)
def solve(y,train,mode):
    init=[.926,2.7245,.512]+({'drift':[-.033],'static':[],'quadratic':[0]}[mode])+[0,.3,.04,.11,.055]*2
    def fun(p):return ((model(p,mode)-y)*wt)[train]
    return least_squares(fun,init,loss='soft_l1',f_scale=.017,x_scale='jac',ftol=1e-12).x
full=np.ones(len(y),bool)
moving=solve(y,full,'drift')
static=solve(y,full,'static')
E,P,L,D=moving[:4]
print('E, P, L, D from ZTF',E,P,L,D)
print('period difference seconds',86400*abs(P/(1-D/1000)-P))
print('amplitudes g and r',moving[[5,7,10,12]])
def primary(k): return E+k*P
def secondary(k):return (E+(k+L)*P)/(1-D/1000)
print('secondary period d, drift min/1000d',P/(1-D/1000),1440*D)
vals=[]
for sector in groups:
    p,q=([1440*(t-2000-primary(k)-j*P/2) for (s,k,e),t in times.items() if s==sector and e==kind] for j,kind in enumerate(['primary','secondary']))
    vals.append(median(q)-median(p))
    print(sector,'all events min',vals[-1],'triplet extremes',min(groups[sector]),max(groups[sector]))
print('advance min',vals[0]-vals[-1])
star=SkyCoord(43.230621,56.483749,unit='deg')
def utc(t):
    target=Time(2459000+t,scale='tdb',format='jd',location=EarthLocation.from_geocentric(0,0,0,unit='m'))
    v=target
    for _ in range(3):v=target-v.light_travel_time(star)
    return (v.utc+units.Quantity(30,'s')).isot[:16]+'Z'
for r in csv.DictReader(open('forecast-2027-01.csv')):
    k=int(r['cycle'])
    a,b,c=primary(k),secondary(k),primary(k+1)
    row=[utc(a),utc(b),utc(c),f'{1440*(b-(a+c)/2):.1f}']
    print(k,*row,'match',row==list(r.values())[1:])
blocks=night//365
res=np.empty((6,len(t)))
for block in np.unique(blocks):
    test=blocks==block
    train=~test
    delta=y.copy()
    for g in np.unique(group):
        i=group==g
        if not (i&train).any():print('no training for group',g);continue
        delta[i]-=np.median(y[i&train])
    for j,mode in enumerate(('drift','quadratic','static')):
        params=solve(delta,train,mode)
        res[j,test]=(model(params,mode)-delta)[test]
    for j,period in enumerate([params[1],2.730331,1.414835],3):
        for i in np.flatnonzero(test):
            use=train&(band==band[i])
            nearest=np.argsort(abs(wrap(t[use]-t[i],period)))[:6]
            res[j,i]=np.median(delta[use][nearest])-delta[i]
    print('block',int(block),'date RMS mmag drift, static',1000*np.sqrt(((res[[0,2]][:,test]*wt[test])**2).sum(1)/len(set(night[test]))))
print('Table 3 date and exposure RMS mmag')
for row in res:print('%.6f %.6f'%(1000*np.sqrt(np.sum((row*wt)**2)/len(dates)),1000*np.sqrt(np.mean(row**2))))

for sector in groups:
    data=np.load(f'maps{sector}.npz')
    labels=np.array([e for (s,k,e) in times if s==sector])
    maps=[np.median(data['maps'][labels==e],axis=0) for e in ('primary','secondary')]
    peaks=[np.unravel_index(x.argmax(),x.shape)[::-1] for x in maps]
    target=np.rint(data['xy']).astype(int)
    print(sector,'target xy, peaks, cosine',target,peaks,np.vdot(*maps)/np.prod([np.linalg.norm(x) for x in maps]))
    pairs=[1440*(times[s,k,'secondary']-t-2.7245022/2) for (s,k,e),t in times.items() if s==sector and e=='primary' and (s,k,'secondary') in times]
    print('pairs, median minutes',len(pairs),np.median(pairs))
errors=[]
for (s,k,e),m in sorted(times.items()):
    if e!='secondary' or (s,k,'primary') not in times or (s,k+1,'primary') not in times:continue
    obs=1440*(m-(times[s,k,'primary']+times[s,k+1,'primary'])/2)
    errors.append([abs(obs-1440*(secondary(k)-primary(k)-P/2)),abs(obs-1440*static[1]*(static[2]-.5))])
a,b=np.array(errors).T
print('median errors min moving, fixed, wins',np.median(a),np.median(b),sum(a<b))
