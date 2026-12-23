# joint combination = product of the per-event (dfreq,dtau) marginal posteriors on a grid (flat priors), as in the LVK joint result
import numpy as np,json,glob,re,os,sys
from scipy.stats import gaussian_kde
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); FX=np.linspace(-.45,.75,121); TX=np.linspace(-.78,1.6,239); GX=np.array(np.meshgrid(FX,TX,indexing='ij')).reshape(2,-1)
def logL(s,n=1200,seed=0):
    x=s[:,4:6].T.astype(float); 
    if x.shape[1]>n: x=x[:,np.random.default_rng(seed).choice(x.shape[1],n,replace=False)]
    d=gaussian_kde(x)(GX).reshape(len(FX),len(TX)); return np.log(d+1e-5*d.max())
def stats(L):
    p=np.exp(L-L.max()); p/=p.sum(); t=p.sum(0); f=p.sum(1); ct=np.cumsum(t); cf=np.cumsum(f); q=lambda c,X:[float(np.interp(v,c,X)) for v in(.05,.5,.95)]
    i=np.abs(FX).argmin(); j=np.abs(TX).argmin(); return dict(t=q(ct,TX),f=q(cf,FX),Q=float(p[p>=p[i,j]].sum()))
def cached(fn):
    c=fn[:-4]+'.kde.npy'
    if os.path.exists(c): return np.load(c)
    L=logL(np.load(fn)['s']).astype(np.float32); np.save(c,L); return L
def inj(tag):
    o={}
    for fn in sorted(glob.glob(f'{H}/data/inj/{tag}_GW*.npz')):
        m=re.match(rf'{tag}_(GW.*)_(\d+)\.npz',os.path.basename(fn)); o.setdefault(m[1],[]).append(fn)
    return o
def pseudo(o,n=1500,seed=1):
    r=np.random.default_rng(seed); K={e:[cached(f) for f in v] for e,v in o.items()}; out=[]
    for _ in range(n): out.append(stats(sum(K[e][r.integers(len(K[e]))] for e in K)))
    return np.array([x['t'][1] for x in out]),np.array([x['f'][1] for x in out]),np.array([x['Q'] for x in out])
