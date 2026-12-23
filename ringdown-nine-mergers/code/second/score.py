# usage: score.py [open]   (nine events stay behind the hidden offset unless the controls pass and 'open' is given)
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import glob,re,json
from run import *
from scipy.stats import gaussian_kde
from scipy.interpolate import RectBivariateSpline
N9='GW250331_013448 GW250813_021200 GW251116_232221 GW250727_180329 GW251105_125919 GW250904_102208 GW251117_213833 GW250727_200148 GW250904_033307'.split()
F=np.linspace(-.4,.4,161); X=np.linspace(-.8,2,281); GX=np.array(np.meshgrid(F,X,indexing='ij')).reshape(2,-1); KA=XS.index(10.)
def LA(z,k=KA,key='A'): a=z[key][k]; a=np.maximum(a-a.max(),-30); return RectBivariateSpline(DF,DT,a,kx=3,ky=3)(F,X)
def LB(z):
    s=z['B'][:,5:7].T.astype(float); s=s[:,::max(1,s.shape[1]//1500)]; w=1.
    d=gaussian_kde(s)(GX).reshape(len(F),len(X)); 
    # edge correction at dtau=-0.8 (samples cannot lie below): reflect
    r=s.copy(); r[1]=-1.6-r[1]; d=d+gaussian_kde(r,bw_method=gaussian_kde(s).factor)(GX).reshape(d.shape); return np.log(d/d.max()+1e-6)
def st(L): p=np.exp(L-L.max()); t=p.sum(0); c=np.cumsum(t)/t.sum(); return np.array([np.interp(v,c,X) for v in (.05,.5,.95)])
def grids(fn):
    c=fn[:-4]+'.g.npy'
    if os.path.exists(c) and os.path.getmtime(c)>os.path.getmtime(fn): return np.load(c)
    z=np.load(fn); g=np.array([LA(z),LB(z),LA(z,XS.index(13.)),LA(z,XS.index(7.)),LA(z,KA,'A2')]).astype(np.float32); np.save(c,g); return g
NM=['A 10M','B','A 13M','A 7M','A 10M flat quadr.']
def inj(tag):
    o={}
    for fn in sorted(glob.glob(f'{D}/inj/{tag}_GW*_*.npz')): o.setdefault(re.match(rf'{tag}_(GW.*)_\d+\.npz',os.path.basename(fn))[1],[]).append(grids(fn))
    return o
def pseudo(o,k,n=1500,seed=1):
    r=np.random.default_rng(seed); return np.array([st(sum(o[e][r.integers(len(o[e]))][k] for e in o)) for _ in range(n)])
if __name__=='__main__':
    f=lambda v:'%+.3f [%+.3f, %+.3f]'%(v[1],v[0],v[2]); g=grids(f'{D}/on_GW250114_082203.npz'); print('GW250114 (LVK -0.01 +0.10 -0.09):',*[f'{n} {f(st(a))};' for n,a in zip(NM[:3],g)]); ok=[a[0]<=0<=a[2] and a[0]<=-.01<=a[2] for a in (st(g[0]),st(g[1]))]
    c=inj('ctl').get('GW250114_082203',[]); ins=[[bool(st(a[k])[0]<=0<=st(a[k])[2]) for a in c] for k in (0,1)]
    for a in c: print('  relativity injection at the same loudness:',*[f'{n} {f(st(b))};' for n,b in zip(NM[:2],a)])
    passed=all(ok) and len(c)>=4 and all(sum(i)>=3 for i in ins); print('CONTROLS','PASS' if passed else 'NOT YET/FAIL',ok,ins); off=float(np.load(D+'/offset.npy')); op='open' in sys.argv and passed; off=0. if op else off
    have=[n for n in N9 if os.path.exists(f'{D}/on_{n}.npz')]; G9={n:grids(f'{D}/on_{n}.npz') for n in have}; print('OPEN' if op else 'BLIND (hidden offset added)',len(have),'events')
    for n in have: print('  %-16s'%n,*[f'{m} {f(st(a)+off)};' for m,a in zip(NM[:3],G9[n])])
    J=[st(sum(G9[n][k] for n in have)) for k in range(5)] if have else None
    if J: print('  JOINT',*[f'{m} {f(j+off)};' for m,j in zip(NM,J)])
    for tag in ('gr','ge'):
        o=inj(tag); 
        if len(o)<9: continue
        for k in (0,1,2,3,4):
            S=np.array([st(a[k]) for v in o.values() for a in v]); P=pseudo(o,k); x=P[:,1]; rng=np.random.default_rng(3); bs=np.std([np.mean([0]) if False else pseudo({e:[v[i] for i in rng.integers(0,len(v),len(v))] for e,v in o.items()},k,40,int(rng.integers(1e9)))[:,1].mean() for _ in range(40)]); t=f'{tag} {NM[k]}: {len(S)} inj, single coverage {np.mean((S[:,0]<=0)&(S[:,2]>=0)):.2f}, joint mean {x.mean():+.3f} (+-{bs:.3f}) scatter {x.std():.3f}, joint 90% interval covers 0 in {np.mean((P[:,0]<=0)&(P[:,2]>=0)):.2f}, mean half-width {np.mean(P[:,2]-P[:,0])/2:.3f}'
            if J and len(have)==9: t+=f' | corrected x {J[k][1]-x.mean()+off:+.3f} +- {np.hypot(x.std(),bs):.3f}'+(f', share of relativity catalogues at or above {np.mean(x>=J[k][1]):.2f}' if op else '')
            print(t)
    if op:
        for k in (0,1): print('leave one out',NM[k],{n[2:]:round(float(st(sum(G9[m][k] for m in have if m!=n))[1]),3) for n in have})
