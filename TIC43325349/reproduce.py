import numpy as np,csv
from scipy.optimize import least_squares
from datetime import date,timedelta
def dt(t):return str(date(1858,11,17)+timedelta(days=int(np.floor(t))))
T,M,N=np.loadtxt('nightly.csv',delimiter=',',skiprows=1,usecols=(0,1,2),unpack=True)
def template(d):
 return np.interp(d,[-100,-13,-10,-7,-4,-1,1,6,14,24,35,44,47,51,58,63,100],[0,0,.1,.32,.72,1,1,.72,.55,.52,.62,.76,.74,.54,.22,0,0])
def fit(i):
 return least_squares(lambda v:template(T[i]-v[0]-N[i]*v[1])-M[i],[61402,581.9],loss='soft_l1',f_scale=.1).x

print('historical epoch and interval',fit(N<0))
for n in np.unique(N[N<0]):print('omit',n,fit((N<0)&(N!=n)))
r=np.loadtxt('triplet.csv',delimiter=',',skiprows=1).mean(0)
diff=-2.5*np.log10(r[0]/r[1])
print('camera bH fractions and difference',r,diff)
z=[dict(mjd=t+61400,magpsf_corr=m+15.245,fid=b) for t,m,b in np.loadtxt('rise.csv',delimiter=',',skiprows=1)]
for x in z:print(dt(x['mjd']),int(x['fid']),x['magpsf_corr'])
rng=np.random.default_rng(43325349)
draw_count=150000
def draw(m,s):return rng.normal(m,s,draw_count)
# Timing informed by historical fit. Approximate shape priors from earlier profiles.
peak=draw(61403.6,3.3);amp=draw(.72,.085);width=np.clip(draw(1,.17),.55,1.55)
def rise(t):return amp*np.interp((t-peak)/width,[-14,-10,-7,-4,-1,0],[0,.10,.32,.72,.98,1])
g=[x for x in z if x['fid']==1 and x['mjd']>61392]
loss=sum(((rise(x['mjd'])-(x['magpsf_corr']-15.245))/.085)**2 for x in g)
only=np.exp(-loss/2);idx=np.argsort(peak);print("ZTF only timing without extra jitter",np.interp(.5,np.cumsum(only[idx])/only.sum(),peak[idx]))
loss+=((.84*rise(61400.062)-diff)/.13)**2
w=np.exp(-loss/2)
i=rng.choice(draw_count,30000,p=w/w.sum())
def normal(m,s):return rng.normal(m,s,len(i))
p=peak[i]+normal(0,1.6);A=amp[i];W=width[i]
mid=p+np.clip(normal(21,5),10,31);second=p+np.clip(normal(45,4),33,57);end=second+np.clip(normal(17,4),8,30)
B=np.clip(normal(.37,.065),.16,A-.08);C=np.maximum(normal(.51,.09),B+.025)
def q(v):return np.percentile(v,[2.5,16,50,84,97.5])
for name,t,y in [('first',p,A),('middle',mid,B),('second',second,C),('end',end,np.zeros(len(i)))]:
 print(name,q(t),[dt(v) for v in q(t)],q(y),q(y+15.245))
def model(t):
 d=t-p
 v=A*np.interp(d/W,[-14,-10,-7,-4,-1,0],[0,.1,.32,.72,.98,1])
 v=np.where(d>0,B+(A-B)*np.maximum(0,1-d/(mid-p))**1.95,v)
 v=np.where(t>mid,B+(C-B)*np.sin(np.clip((t-mid)/(second-mid),0,1)*np.pi/2)**2,v)
 return np.where(t>second,C*np.maximum(0,1-(t-second)/(end-second)),v)

print('end magnitude above is the fixed model intercept, without historical scatter')
rows=list(csv.reader(open('TIC43325349_daily_forecast.csv')))
print(*rows[0])
assert len(rows)==16
for t,row in zip(np.arange(61401.5,61416),rows[1:]):
    v=np.round(q(15.245+model(t)+normal(0,.045)),2)
    print(dt(t),*v,'match',dt(t)==row[0] and np.array_equal(v,np.array(row[1:],float)))
x,y=np.loadtxt('baseline.csv',skiprows=1,delimiter=',',unpack=True)
print('historical baseline g',np.interp([.025,.16,.50,.84,.975],x,y))
print('period discrepancy in quoted standard errors',(597.6-fit(N<0)[1])/7.4)
