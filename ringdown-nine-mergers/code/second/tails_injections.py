# second program, relativity injections, run again with filled tails (likelihood to the power 0.4, weights L^0.6), exactly as was done for the nine events; same seeds, so the same signals in the same noise
import sys,os,glob,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from run import *
import core
OUT=D+'/tails_inj/'; os.makedirs(OUT,exist_ok=True); w,nw=int(sys.argv[1]),int(sys.argv[2])
N9='GW250331_013448 GW250813_021200 GW251116_232221 GW250727_180329 GW251105_125919 GW250904_102208 GW251117_213833 GW250727_200148 GW250904_033307'.split()
S={n:sorted(int(f[:-4].rsplit('_',1)[1]) for f in glob.glob(f'{D}/inj/gr_{n}_[0-9]*.npz')) for n in N9}
J=[(n,S[n][k]) for k in range(9) for n in N9 if k<len(S[n])]; J=[j for j in J if j!=('GW251116_232221',9)]   # that one is a fit that failed (loudness 0)
def wq(x,w,q=(.05,.5,.95)): o=np.argsort(x); c=np.cumsum(w[o]); return np.interp(q,c/c[-1],x[o]).round(3)
print('START',len(J),time.ctime(),flush=True); DD={}; T0=time.time()
for i,(n,sd) in enumerate(J):
    fn=f'{OUT}tail_gr_{n}_{sd}.npz'
    if i%nw!=w or os.path.exists(fn): continue
    if n not in DD: DD.clear(); core.Det.white.__defaults__[0].clear(); DD[n]=load(n)
    t0=time.time(); tab=dict(np.load(f'{D}/table_T.npz')); z=np.load(f'{D}/on_{n}.npz'); snr=float(np.sqrt((z['snr']**2).sum())); rng=np.random.default_rng([sd,sum(map(ord,n))])
    d,Mc,tr=draw(n,rng,np.sqrt(max(snr**2-4,25)),tab,DD[n],[*z['best'][:5],z['snr']/snr],0.); zi=np.load(f'{D}/inj/gr_{n}_{sd}.npz'); b=zi['best']
    wv=Wave(T); L=Like(d,wv,4,[(-1.2,.12)]*2); rng=np.random.default_rng(21); _,r2=L(b[None],True)
    def f(P):
        lp=lprior(P); ok=np.isfinite(lp)&(abs(P[:,3]-b[3])<.03)&(abs(P[:,4]-b[4])<.03); o=np.full(len(P),-np.inf)
        if ok.any(): o[ok]=lp[ok]+.4*L(P[ok])
        return o
    P=np.c_[ball(b,64,rng,np.array([2.5,.1,.12,.0008,.0008])),rng.normal(0,.08,64),rng.uniform(-.6,1.,64)]
    C,a=stretch(f,P,1700,rng,.25,5); X=C.reshape(-1,8).astype(np.float64); l=(X[:,7]-lprior(X[:,:7]))/.4; W=np.exp(.6*(l-l.max()))
    np.savez_compressed(fn,s=X[:,5:7].astype(np.float32),w=W.astype(np.float32)); p=zi['B'][:,6]
    print(n,sd,'loudness again %.2f (file %.2f)'%(np.sqrt(r2.sum()),np.sqrt((zi['snr']**2).sum())),'effective %.0f'%(W.sum()**2/(W**2).sum()),'dtau',wq(X[:,6],W),'plain',np.quantile(p,[.05,.5,.95]).round(3),'drift %.2f'%rhat(C).max(),'%.0f s, total %.0f'%(time.time()-t0,time.time()-T0),flush=True)
print('RESULT done',time.ctime(),flush=True)
