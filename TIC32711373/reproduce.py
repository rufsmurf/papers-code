"""Recomputes the ephemeris and predictions for TIC 32711373 from TIC32711373_photometry.csv, and the Gaia results from TIC32711373_gaia.csv. Needs NumPy, SciPy and Astropy.
Not included: the extraction of the light curves from the TESS images, the difference images, the fits with circular discs and the visibility."""
import csv, numpy as np
from scipy.optimize import least_squares
R = list(csv.DictReader(open('TIC32711373_photometry.csv')))
rng = np.random.default_rng(1)
def get(survey, note=''):
    q = [r for r in R if r['survey'] == survey and note in r['note']]
    return np.array([[float(r['BJD_TDB']), float(r['relative_flux']), float(r['uncertainty'] or 'nan')] for r in q])
def trap(x, tot, flat, d):
    h, f = tot/2, flat/2
    return 1-d*np.clip((h-np.abs(x))/max(h-f, 1e-3), 0, 1)
def eclipse(t, y, c0, tot, flat, d, name, n=200):
    x = t-c0
    m = lambda p: trap(x-p[0], *p[1:4])*(p[4]+p[5]*x/5)
    go = lambda yy, p0: least_squares(lambda p: (m(p)-yy)/.004, p0, loss='soft_l1', x_scale=[.05, .1, .1, .01, .01, .01])
    r = go(y, [0, tot, flat, d, np.median(y), 0]); res = y-m(r.x); b = np.floor(t-t[0]).astype(int)
    B = np.array([go(m(r.x)+res*rng.choice([-1, 1], b.max()+1)[b], r.x).x[:4] for _ in range(n)]); e = np.std(B, 0)
    print('%-22s mid %.3f +- %.3f  total %.2f +- %.2f d  flat %.2f +- %.2f d  depth %.1f +- %.1f %%' % (name, c0+r.x[0], e[0], r.x[1], e[1], r.x[2], e[2], 100*r.x[3], 100*e[3]))
    DRAW[name] = c0+B[:, 0]; DUR[name] = r.x[1]
    return c0+r.x[0]
DRAW, DUR = {}, {}
a = get('TESS S9'); a = a[np.isfinite(a[:, 1]) & (abs(a[:, 0]-2458557.8) < 9)]
T9 = eclipse(a[:, 0], a[:, 1], 2458557.8, 7.4, 4.4, .2, 'S9 r=1.3')
T89, T111 = [], []
for r in ('0.9', '1.4', '1.9'):
    a = get('TESS S89', r); T89.append(eclipse(a[:, 0], a[:, 1], 2460727.33, 7.4, 4.4, .2, 'S89 r='+r))
    a = get('TESS S111', r); T111.append(eclipse(a[:, 0], a[:, 1], 2461381.34, 3.7, 1.9, .066, 'S111 r='+r))
P = (np.mean(T89)-T9)/5
print('P = %.4f d; S89 spread gives %.4f to %.4f' % (P, (min(T89)-T9)/5, (max(T89)-T9)/5))
rho = lambda z: np.sum(18*(np.sqrt(1+z*z/9)-1))
def cost(t, y, s, p): return rho((y-trap((t-T9+p/2) % p-p/2, 7.45, 4.4, .205))/s)
grid = np.exp(np.arange(np.log(100), np.log(1500), 2e-4))
for name, floor in (('ATLAS', .019), ('ASAS-SN', .03)):
    a = get(name); s = np.maximum(a[:, 2], floor); c = np.array([cost(a[:, 0], a[:, 1], s, p) for p in grid]); c0 = rho((a[:, 1]-1)/s); out = []
    for i in np.argsort(c):
        if all(abs(grid[i]/q-1) > .01 for q, _ in out): out.append((grid[i], c0-c[i]))
        if len(out) == 4: break
    print(name, 'period search 100-1500 d at fixed TESS epoch and eclipse shape, best periods (improvement):', ', '.join('%.2f (%.0f)' % x for x in out))
    fine = np.arange(433, 435, .004); near = a[np.abs((a[:, 0]-T9+217) % 433.9-217) < 14]
    best = lambda q: fine[np.argmin([cost(q[:, 0], q[:, 1], np.maximum(q[:, 2], floor), p) for p in fine])]
    b = [best(near[rng.integers(0, len(near), len(near))]) for _ in range(150)]
    print(name, 'fine period %.3f, bootstrap 68%%: %.3f to %.3f' % (best(near), *np.percentile(b, [16, 84])))
    x = np.abs((a[:, 0]-T9+P/2) % P-P/2) < 2; print(name, 'inside core:', x.sum(), 'groups, mean flux %.3f' % a[x, 1].mean())
g = np.array([[float(r['BJD_TDB']), float(r['relative_flux'])] for r in R if r['survey'] in ('ATLAS', 'ASAS-SN')])
for n in (4, 5, 6, 10):                            # number of cycles between the two TESS eclipses
    p = 5*P/n; x = np.abs((g[:, 0]-T9+p/2) % p-p/2) < 2
    print('%2d cycles, %.2f d: %d of %d ground-based measurements within 2 d of mid-eclipse are above 92%%' % (n, p, (g[x, 1] > .92).sum(), x.sum()))
for b in ('g', 'V'):
    q = np.array([[float(r['BJD_TDB']), float(r['relative_flux'])] for r in R if r['survey'] == 'ASAS-SN' and r['band'] == b]); x = np.abs((q[:, 0]-T9+P/2) % P-P/2) < 2
    print('ASAS-SN %s inside core: %d groups, mean flux %.3f' % (b, x.sum(), q[x, 1].mean()))
T0 = np.mean(T89); A = ('0.9', '1.4', '1.9')
print('Primary: BJD %.3f + %.4f E' % (T0, P))
def predict(kind, E):
    mid = (T0 if kind == 'primary' else np.mean(T111))+P*E; q = []
    for r in A:                                    # every combination of apertures; 95% range of the draws
        for s in A if kind == 'secondary' else ('',):
            q.append(np.percentile((DRAW['S111 r='+s] if s else DRAW['S89 r='+r])+E*(DRAW['S89 r='+r]-DRAW['S9 r=1.3'])/5, [2.5, 97.5]))
    q = np.array(q); print('  %-9s E=%d  %.3f  range %.3f to %.3f' % (kind, E, mid, q[:, 0].min(), q[:, 1].max()))
for k, E in (('primary', 2), ('secondary', 1), ('primary', 3), ('secondary', 2), ('primary', 4)): predict(k, E)
off = np.mean(T111)-(T0+P); print('secondary offset %.3f d, phase %.4f' % (off, off/P))
ec = (off-P/2)*np.pi/(2*P); es = [(DUR[a]-DUR['S111 r='+r])/(DUR[a]+DUR['S111 r='+r]) for a in DUR if 'S111' not in a for r in A]
print('central, edge-on eclipses: first-order timing estimate e cos w ~ %.4f, duration estimate |e sin w| ~ %.3f to %.3f' % (ec, min(es), max(es)))
G = list(csv.DictReader(open('TIC32711373_gaia.csv')))
def gaia(ob, q): return np.array([[float(r['BJD_TDB']), float(r['value']), float(r['uncertainty'])] for r in G if r['object'].startswith(ob) and r['quantity'] == q])
ph = lambda t: (t-T0+P/2) % P-P/2
for q in ('G', 'BP', 'RP'):                        # formal flux errors only
    F = []
    for ob in ('target', 'neighbour'):
        a = gaia(ob, q); x = abs(ph(a[:, 0])); med = np.median(a[x > 6, 1]); i = x < 3.7; F.append((med, a[i, 1].mean()))
        print('Gaia %-2s %-9s %d transits in eclipse, loss %.1f +- %.1f %%' % (q, ob, i.sum(), 100*(1-F[-1][1]/med), 100*np.linalg.norm(a[i, 2])/i.sum()/med))
    print('Gaia %-2s both together: loss %.1f %%' % (q, 100*(1-sum(f[1] for f in F)/sum(f[0] for f in F))))
V = [r for r in G if r['quantity'] == 'RV' and not r['flag'].startswith('not used')]
for lab, S in (('34 velocities', V), ('valid only', [r for r in V if r['flag'] == 'valid'])):
    t, v, s = (np.array([float(r[k]) for r in S]) for k in ('BJD_TDB', 'value', 'uncertainty'))
    for k in (1, 2):
        D = np.array([np.sin(2*np.pi*(t-T0)/(k*P)), np.ones(len(t))]).T/s[:, None]; c = np.linalg.lstsq(D, v/s, rcond=None)[0]
        red = np.sum((D@c-v/s)**2)/(len(t)-2); print('%s, %.1f d: sine coefficient %.1f +- %.1f km/s' % (lab, k*P, c[0], np.sqrt(np.linalg.inv(D.T@D)[0, 0]*red)))

# Approximate geocentric UTC and apparent solar separation for Table 1.
from astropy.coordinates import SkyCoord,EarthLocation,get_sun
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
star=SkyCoord('09h35m26.21s -43d56m13.5s')
def earth_time(bjd):
    target=Time(bjd,scale='tdb',format='jd',location=EarthLocation.from_geocentric(0,0,0,unit='m'))
    v=target
    for _ in range(3):v=target-v.light_travel_time(star)
    sun=get_sun(v)
    print('BJD %.6f UTC %s solar angle %.2f deg'%(bjd,v.utc.isot,star.transform_to(sun.frame).separation(sun).deg))
for mid in [T0+2*P,np.mean(T111)+P,T0+3*P,np.mean(T111)+2*P,T0+4*P]:
    earth_time(mid)
print('contacts assuming published disc durations')
for delta in (-3.85,-2.15,2.15,3.85):earth_time(T0+2*P+delta)

# Section 3, published DR3 parallax and apparent G. First-order errors.
plx,err,gmag=.227,.019,14.4
print('DR3 distance kpc, error',1/plx,err/plx**2)
print('absolute G before extinction, error',gmag+5*np.log10(plx)-10,5*err/plx/np.log(10))
print('first-order eccentricity range',np.hypot(ec,[min(es),max(es)]))
print('secondary delay from halfway (days)',off-P/2)
