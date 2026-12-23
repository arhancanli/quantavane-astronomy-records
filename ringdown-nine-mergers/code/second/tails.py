# program B again for the nine events with a flattened likelihood (power 0.4) so that the tails, which decide the joint value, are filled; weights L^0.6
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from run import *
def wq(x,w,q=(.05,.5,.95)):
    o=np.argsort(x); c=np.cumsum(w[o]); return np.interp(q,c/c[-1],x[o]).round(3)
for n in sys.argv[1:]:
    fn=f'{D}/tail_{n}.npz'
    if os.path.exists(fn): continue
    t0=time.time(); d=load(n); b=np.load(f'{D}/on_{n}.npz')['best']; wv=Wave(T); L=Like(d,wv,4,[(-1.2,.12)]*2); rng=np.random.default_rng(21)
    def f(P):
        lp=lprior(P); ok=np.isfinite(lp)&(abs(P[:,3]-b[3])<.03)&(abs(P[:,4]-b[4])<.03); o=np.full(len(P),-np.inf)
        if ok.any(): o[ok]=lp[ok]+.4*L(P[ok])
        return o
    P=np.c_[ball(b,64,rng,np.array([2.5,.1,.12,.0008,.0008])),rng.normal(0,.08,64),rng.uniform(-.6,1.,64)]
    C,a=stretch(f,P,1700,rng,.25,5); X=C.reshape(-1,8).astype(np.float64); l=(X[:,7]-lprior(X[:,:7]))/.4; w=np.exp(.6*(l-l.max()))
    np.savez_compressed(fn,s=X[:,5:7].astype(np.float32),w=w,P=X[:,:5].astype(np.float32))
    print(n,'n',len(X),'effective %.0f'%(w.sum()**2/(w**2).sum()),'dtau 5/50/95',wq(X[:,6],w),'dfreq 5/50/95',wq(X[:,5],w),'drift',rhat(C).max().round(2),'%.0f s'%(time.time()-t0),flush=True)
