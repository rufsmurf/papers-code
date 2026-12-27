"""Recomputes the numbers in the summary from the csv files. Python 3, no extra packages."""
import csv, math

mag = lambda flux: 23.9-2.5*math.log10(flux)
# Normal equations for the six i detections. Days relative to MJD 61390.
r=list(csv.DictReader(open('fit.csv')))
n,s,st,sm,stt,stm=[sum(float(a[k]) for a in r) for k in r[0]]
mt,mm=61390+st/s,sm/s
sxx=stt-st*st/s
slope=(stm-st*sm/s)/sxx
print('ZTF detections',int(n))
fit = lambda t: mm+slope*(t-mt)
print('decline in i: %.3f +/- %.3f mag per day' % (slope, sxx**-.5))
for day, t in (('24 Dec', 61398), ('28 Dec', 61402), ('31 Dec', 61405)):
    print('expected i on %s (0h UT): %.2f' % (day, fit(t)))

# Colour on 17 December
# ATLAS Chile nightly estimate and ZTF peak as given in the project photometry.
c=dict(mjd=61391.23266,mag_ab=17.977,mag_err=.075)
t = float(c['mjd'])
err = math.hypot(float(c['mag_err']), math.sqrt(1/s+(t-mt)**2/sxx))
print('c - i on 17 Dec: %.2f +/- %.2f' % (float(c['mag_ab'])-fit(t), err))

from datetime import date
from statistics import median
hist=list(csv.DictReader(open('ZTF26aclnqtx_history.csv')))
atlas=[r for r in hist if r['survey']=='ATLAS']
old=[r for r in atlas if r['utc_date']<'2026-12-10']
def sn(r):return float(r['flux_uJy'])/float(r['flux_err_uJy'])
m=median(map(sn,old))
scale=1.4826*median(abs(sn(r)-m) for r in old)
print('pre Dec 10 means, dates, median, MAD scale, below -5',len(old),len(set(r['utc_date'] for r in old)),m,scale,sum(sn(r)/scale < -5 for r in old))
def day(r):return date.fromisoformat(r['utc_date'])
events=[]
for r in sorted(atlas,key=lambda r:float(r['mjd'])):
    if sn(r)/scale<=5:continue
    if not events or float(r['mjd'])-float(events[-1][-1]['mjd'])>=10:events.append([])
    events[-1].append(r)
first=[]
for group in events:
    if len(set(map(day,group)))<2 and not any(sn(r)/scale>8 and int(r['n_exposures'])>=3 for r in group):continue
    first.append(day(group[0]))
    r=max(group,key=lambda r:float(r['flux_uJy']))
    print('first, brightest, band, AB, significance',first[-1],day(r),r['filter'],round(mag(float(r['flux_uJy'])),2),round(sn(r)/scale,3))
print(len(first),'outbursts, calendar gaps',[(b-a).days for a,b in zip(first,first[1:])])
def phot(d,b):
    return next(r for r in hist if r['utc_date']==d and r['filter']==b and r['mag_ab'])
def delta(a,b):
    return '%.3f +/- %.3f'%(float(a['mag_ab'])-float(b['mag_ab']),math.hypot(float(a['mag_err']),float(b['mag_err'])))
for b in 'gr':print('2021 Oct 14 minus 10',b,delta(phot('2021-10-14',b),phot('2021-10-10',b)))
print('2021 g-r',delta(*[phot('2021-10-10',b) for b in 'gr']))
print('i amplitude',delta(phot('2024-01-20','i'),dict(mag_ab=18.022,mag_err=.053)))
for r in hist:
    if r['mag_ab'] and (r['survey']!='ATLAS' or r['utc_date']>='2026-12-10'):
        print(r['survey'],r['utc_date'],r['filter'],r['mag_ab'],r['mag_err'])

for row in csv.DictReader(open('weights.csv')):
    station,band,t,n,w,b,c=row.values()
    w,b,c=map(float,(w,b,c))
    flux=b/w
    error=math.sqrt(max(1,(c-b*b/w)/max(1,int(n)-1))/w)
    print('ATLAS',station,band,t,n,'%.2f +/- %.2f uJy'%(flux,error),'AB' if flux>3*error else 'limit',round(mag(flux if flux>3*error else max(0,flux)+3*error),2))
