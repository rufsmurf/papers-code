import numpy as np,csv
def read(name):return list(csv.DictReader(open(name+'.csv')))
E,P=2459271.6568173873,.14302421614650762
print('ZTF adopted minutes, FWHM min, conditional 95% period days',P*1440,2.35482*.003370214727742599*1440,np.percentile([float(r['period']) for r in read('bootstrap')],[2.5,97.5]).tolist())
v=read('visits')
t,y=np.array([[float(r['bjd']),float(r['residual_mJy'])] for r in v]).T
cam=np.array([r['band']+r['camera'] for r in v])
z=np.empty_like(y)
for c in np.unique(cam):
    j=cam==c
    z[j]=(y[j].mean()-y[j])/y[j].std(ddof=1)
for band in 'gV':
    j=np.array([r['band']==band for r in v])
    a=abs(((t[j]-E)/P+.5)%1-.5)
    i=a<.04;b=(a>.15)&(a<.4)
    blocks=np.floor((t[j]-2457000)/30)
    m=np.array([[f[h].sum() for f in [y[j]*i,i,y[j]*b,b]] for h in [blocks==k for k in np.unique(blocks)]])
    h=m[np.random.default_rng(1331345).integers(0,len(m),(9999,len(m)))].sum(1)
    print(band,j.sum(),i.sum(),(y[j][i]<0).sum(),y[j][b].mean()-y[j][i].mean(),np.percentile(h[:,2]/h[:,3]-h[:,0]/h[:,1],[2.5,97.5]).tolist())
# Equations 3 and Table 3. Fold in batches to limit memory.
x=t-t.min()
freq=1.5+np.arange(int(14.5*x.max()/.02)+1)*(.02/x.max())
print('visits, span d, trials',len(x),x.max(),len(freq))
best={}
for k in range(0,len(freq),1024):
    f=freq[k:k+1024]
    bins=(f[:,None]*(50*x)).astype(np.int32)%50+50*np.arange(len(f),dtype=np.int32)[:,None]
    def windows(weights):
        h=np.bincount(bins.ravel(),weights,minlength=50*len(f)).reshape(-1,50)
        return h+np.roll(h,-1,1)+np.roll(h,-2,1)+np.roll(h,-3,1)
    n=windows(None)
    score=windows(np.tile(z,len(f)))/np.sqrt(np.maximum(1,n*(1-n/len(t))))
    score[(n<40)|(n>len(t)-40)]=-np.inf
    group=np.floor((f-1.5)*100).astype(int)
    for g in np.unique(group):
        a,b=np.searchsorted(group,[g,g+1])
        i,j=divmod(score[a:b].argmax(),50)
        i+=a
        if g not in best or score[i,j]>best[g][0]:best[g]=(score[i,j],f[i],j,n[i,j])
win=sorted(best.values(),reverse=True)
print(len(win),"frequency groups")
print('top two score, frequency, start bin, count',win[:2],'period min',1440/win[0][1])
for s in (18,58,85):
    r=np.load(f'sector{s}.npz')
    # Convert the fitted peak coefficient to integrated 5 by 5 template flux.
    cx,cy={18:(4.993088169530591,4.094520620556077),
           58:(4.319869373455704,4.078546695197894),
           85:(4.454557719775558,4.176214370759118)}[s]
    Y,X=np.mgrid[2:7,2:7]
    norm=np.exp(-((X-cx)**2+(Y-cy)**2)/(2*.8**2)).sum()
    u=r['btjd'];flux=r['flux']*norm;a=flux.copy()
    for day in np.unique(np.floor(u)):
        j=np.floor(u)==day
        a[j]-=np.median(a[j])
    scores=[]
    for _,f,j,_ in win:
        i=((u-(t.min()-2457000))*f-j/50)%1<.08
        c=a[~i].mean()-a[i].mean() if i.any() else np.nan
        scores.append((c*np.sqrt(i.sum()*(1-i.mean()))/a.std(ddof=1),i.sum(),c))
    sc=np.array(scores)[:,0]
    print(s,len(u),'evaluable',np.isfinite(sc).sum(),'rank, inside, contrast',[(1+sum(sc>sc[k]),*scores[k][1:]) for k in range(2)])
    cycles=(u-(E-2457000))/P
    vals=[];normal=[]
    for k in np.unique(cycles.round()):
        p=cycles-k
        i=abs(p)<(.073 if s==18 else .04)
        o=(abs(p)>.15)&(abs(p)<.40)
        if i.sum()<(1 if s==18 else 4) or o.sum()<(2 if s==18 else 20):continue
        low=s==58 and abs(E-2457000+k*P-2902.74163)<2
        if not low:normal.append(np.median(flux[o])-np.median(flux[i]))
        if s==58:
            l=o&(p<0);h=o&(p>0)
            if l.any() and h.any():
                line=np.interp(p[i],[np.median(p[l]),np.median(p[h])],[np.median(flux[l]),np.median(flux[h])])
                vals.append((low,np.median(line-flux[i])))
    print('positive cycles',sum(np.array(normal)>0),len(normal))
    if vals:
        for state in [True,False]:
            q=[v for flag,v in vals if flag==state]
            print('low state',state,len(q),np.median(q))
            if state:lowflux=np.median(q)
        print('decline %',100*(1-lowflux/np.median(q)))
# Red channel. Input is a project table of deficits relative to 17.5.
r=read('events')
t={int(a['id']):float(a['time']) for a in r}
h={int(a['id']):float(a['seconds'])/172800 for a in r}
night=np.array([int(a['night']) for a in r])
mag=np.array([17.5+float(a['delta']) for a in r])
base=np.median([np.median(mag[night==k]) for k in np.unique(night)])
low=mag>=base+.80
print('red rows, nights, reference, faint rows and dates',len(r),len(set(night)),base,low.sum(),len(set(night[low])))
bounds=[]
for a in read('bounds'):
    k=int(a['id']);j=int(a['after'])
    bounds.append((t[k]-h[k],t[j]+h[j]))
l,u=np.array(bounds).T
print('second difference d',l[0]+l[2]-2*u[1],u[0]+u[2]-2*l[1])
A=t[110517776]+h[110517776];Z=t[110615113]-h[110615113]
q={}
for a in r:
    if a['strict']=='True' and a['zero']=='True' and float(a['upper'])<0:
        q.setdefault(a['night'],int(a['id']))
cover=.97290
for a in read('witness'):
    k=int(a['expid']);n=int(a['cycle_offset'])
    lo,hi=[int(a['period_'+s+'_nanoday'])/1e9 for s in ('from','to')]
    assert k in q.values() and lo<=cover<hi
    assert A+max(lo*n,hi*n)<t[k]-h[k] and t[k]+h[k]<Z+min(lo*n,hi*n)
    cover=hi
assert cover>=14.244
starts=[];ends=[]
for k in q.values():
    nmax=int(abs(t[k]-A)/.97290)+4
    n=np.arange(-nmax,nmax+1);n=n[n!=0]
    a=(t[k]+h[k]+1/86400-Z)/n;b=(t[k]-h[k]-1/86400-A)/n
    lo=np.minimum(a,b);hi=np.maximum(a,b)
    ok=(lo<14.244)&(hi>.97290)
    starts.extend(lo[ok]);ends.extend(hi[ok])
a=np.sort(starts);b=np.sort(ends)
for L in [.97290,2]:
    g=np.r_[L,b[(b>L)&(b<14.244)],14.244]
    print('bright dates, links, lower period, min conflicts',len(q),len(read('witness')),L,(np.searchsorted(a,g)-np.searchsorted(b,g,'right')).min())
