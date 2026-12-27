import csv,json
import numpy as np
from astropy.coordinates import get_body_barycentric,SkyCoord
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
N=20000
rng=np.random.default_rng(20300711)
L,S=sorted(csv.DictReader(open('DR4.csv')),key=lambda r:-float(r['parallax']))
names=['ra','dec','parallax','pmra','pmdec']
def vals(r,keys):
    return np.array([float(r[k]) for k in keys])
a,d=np.radians(vals(L,names[:2]))
print(SkyCoord(*vals(L,names[:2]),unit='deg').get_constellation())
cat=(vals(L,names)-vals(S,names))*[3.6e6*np.cos(d),3.6e6,1,1,1]
K=dict(k_m=12.575,k_msigcom=.031) # unresolved 2MASS Ks, paper section on mass
def mass(f,k=float(K['k_m']),p=float(L['parallax'])):
    x=k-2.5*np.log10(f)+5*np.log10(p)-10-7.5
    return 10**np.polynomial.polynomial.polyval(x,[-.642,-.208,-.000843,.00787,.000142,-.000213])
print('Ks fractions .25 .40 .70 1',mass([.25,.4,.7,1]))
print('all flux with 2% scatter',np.percentile(mass(1,rng.normal(float(K['k_m']),float(K['k_msigcom']),N),rng.normal(float(L['parallax']),float(L['parallax_error']),N))*rng.normal(1,.02,N),[16,50,84]))
def read(r):
    rows=[]
    for z in csv.DictReader(open(r['source_id']+'.epoch')):
        def arr(k):return z[k].strip('()').split(', ')
        for i,b in enumerate(arr('used_by_agis_al')):
            if b!='true':continue
            t,ang,c,y,e=[float(arr(k)[i]) for k in ['obs_time_tcb','scan_pos_angle','colour_factor_al','centroid_pos_al','centroid_pos_error_al']]
            t=t/3.15576e16-7.5
            u,v=np.sin(np.radians(ang)),np.cos(np.radians(ang))
            rows.append([t,u,v,float(z['parallax_factor_al']),u*t,v*t,c,y,np.hypot(e,float(z['agis_source_excess_noise']))])
    return np.array(rows)
data=[read(r) for r in (L,S)]
times=np.unique(np.concatenate([q[:,0] for q in data]))
edges=times[1:][np.diff(times)*365.25>4]
B=len(edges)+1
print('blocks',B)
def fit(q,cut=0):
    q=q[abs(q[:,1:6]@cat)>cut]
    X,y,e=q[:,1:7],q[:,7],q[:,8]
    w=e**-2
    for _ in range(12):
        h=X.T*w
        beta=np.linalg.solve(h@X,h@y)
        w=np.minimum(1,2.5*e/np.maximum(abs(y-X@beta),1e-12))/e**2
    print(len(y),beta,np.std(y-X@beta))
    block=np.searchsorted(edges,q[:,0],side='right')
    A=np.zeros((B,6,7))
    np.add.at(A,block,h.T[:,:,None]*np.column_stack([X,y])[:,None,:])
    return beta[:5],A
def covariance(r):
    e=vals(r,[k+'_error' for k in names])
    C=np.eye(5)
    for i,k in enumerate(names):
        for j in range(i+1,5):
            C[i,j]=C[j,i]=float(r[k+'_'+names[j]+'_corr'])
    return C*np.outer(e,e)
def flux(r,n):
    return rng.normal(*vals(r,['phot_g_mean_flux','phot_g_mean_flux_error']),n)
F=1/(1+float(L['phot_g_mean_flux'])/float(S['phot_g_mean_flux']))
f=1/(1+flux(L,N)/flux(S,N))
m=rng.uniform(.27,.42,N)
t=Time(Time('2030-01-01').jd+np.arange(-730,2190)/4,format='jd')
ex,ey,ez=get_body_barycentric('earth',t).xyz.value
px=np.sin(a)*ex-np.cos(a)*ey
py=np.sin(d)*(np.cos(a)*ex+np.sin(a)*ey)-np.cos(d)*ez
dt=t.tcb.jyear-2017.5
days=np.arange(151,243)*4+730
def gain(b,p,M,fraction):
    u=b/np.sqrt(8.144*p*M)
    return 100*fraction*((u*u+2)/(u*np.sqrt(u*u+4))-1)
def evaluate(P,curve=False):
    results=[]
    for Q in np.array_split(P,max(1,len(P)//250)):
        x,y,p,v,w=Q.T[:,:,None]
        b=np.hypot(x+v*dt+p*px,y+w*dt+p*py)
        j=b.argmin(axis=1)
        assert j.min()>0 and j.max()<len(t)-1
        results.append(np.column_stack([j,b.min(axis=1),b[:,days] if curve else b[:,:0]]))
    return np.vstack(results).T
def date(j):return t[int(round(j))].iso[:10]
def pct(x):return np.percentile(x,[50,16,84],axis=-1)
rows=[['model','mass_Msun','peak_UTC_2030','date_p16','date_p84','b_mas','b_p16','b_p84','G_gain_percent','G_p16','G_p84','P_gt2','P_gt5','P_gt10']]
table=[['Model','Peak in July 2030 (UTC)','Minimum separation (mas)','Peak combined G gain']]
def report(label,P,curve=False):
    j,b,*daily=evaluate(P,curve)
    p=P[:,2]
    if curve:
        bands=pct(gain(np.array(daily),p,m,f))
    for M in ([.27,.36,.42,m] if len(P)>1 else [.27,.36,.42]):
        g=gain(b,p,M,F if len(P)==1 else f)
        if len(P)==1:
            rows.append([label,M,date(j[0]),'','',round(b[0],4),'','',round(g[0],3),*['']*5])
            continue
        dates=list(map(date,pct(j)))
        B0,G=pct(b),pct(g)
        mix=np.ndim(M)>0
        rows.append([label,'U(0.27-0.42)' if mix else M,*dates,*B0.round(4),*G.round(3),*[np.mean(g>h) for h in (2,5,10)]])
        if mix:
            def interval(x):return '{:.2f} ({:.2f}–{:.2f})'.format(*x)
            table.append([label,'{} ({}–{})'.format(*[int(s[-2:]) if s[5:7]=='07' else s for s in dates]),interval(B0),interval(G)+'%'])
report('Catalogue',cat[None])
counts=rng.multinomial(B,np.ones(B)/B,N)
def bootstrap(A):
    H=(counts @ A.reshape(B,-1)).reshape(N,6,7)
    return np.linalg.solve(H[:,:,:6],H[:,:,6:])[:,:5,0]
origin=np.r_[cat[:2],0.,0.,0.]
for cut in [0,200,250,300]:
    (l,A),(s,D)=[fit(q,cut) for q in data]
    central=origin+l-s
    report(f'Projected AL > {cut} mas' if cut else 'All accepted CCDs',central[None])
    if not cut:
        report('Joint bootstrap',origin+bootstrap(A)-bootstrap(D),True)
        report('Tripled formal errors',rng.multivariate_normal(central,9*(covariance(L)+covariance(S)),N))

for row in rows: print(*row)
flags={r['transit_id']:r['blended'] for r in csv.DictReader(open(S['source_id']+'.epoch'))}
phot=sorted((float(r['g_mag']),flags.get(r['transit_id']),r['phot_ccd_proc_flags']) for r in csv.DictReader(open('source_phot.csv')) if int(r['g_n_obs'] or 0)>=7)
print('source transits',len(phot),'brightest 13', [b for _,b,_ in phot[:13]])
clean=np.array([g for g,b,c in phot if b=='false' and all(int(x)==0 for x in c.strip('()').split(',')[:9])])
print('clean',len(clean),1.4826*np.median(abs(clean-np.median(clean))))

print('catalogue separation mas, source fraction',np.linalg.norm(cat[:2]),F)
for r in (L,S):print('parallax, RUWE, multiple peaks %',r['parallax'],r['ruwe'],r['ipd_frac_multi_peak'])
for year in [2027,2028]:
    epoch=Time(str(year)+'-03-15')
    x,y,z=get_body_barycentric('earth',epoch).xyz.value
    proj=[np.sin(a)*x-np.cos(a)*y,np.sin(d)*(np.cos(a)*x+np.sin(a)*y)-np.cos(d)*z]
    sep=-cat[:2]-cat[3:]*(epoch.tcb.jyear-2017.5)-cat[2]*np.array(proj)
    print(year,'source east north distance mas',*sep,np.linalg.norm(sep))
ref=list(csv.reader(open('lens_vela_table.csv')))
print('rows differing from published CSV', [i for i,r in enumerate(rows) if list(map(str,r))!=ref[i]])
for row in table:print(*row)
