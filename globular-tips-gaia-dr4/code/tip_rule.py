"""The likelihood of the rule (program 1): finite number of giants by order statistics (Gontcharov et al. 2026, eq. 2.6 to 2.8), shared errors as signed modes with unit Gaussians, one-sided profile likelihood at 95 per cent, expected limits from synthetic data without axions.
python code/tip_rule.py [N synthetic sets, default 1000] -> logs/tip_rule_N.log          python code/tip_rule.py lf -> data/lf.json (luminosity function, amendment A1)"""
from tips_lib import *
import sys,json
from scipy.interpolate import PchipInterpolator,CubicSpline
from scipy.optimize import minimize,least_squares
from scipy.stats import norm
from scipy.special import gammaln
T=[{k:float(v) for k,v in r.items()} for r in rows('tips.csv')]
fs={m:PchipInterpolator(np.r_[-1,-.5,G0],np.r_[v[2],v[1],v]) for m,v in TB.items()}
def dS(mh,g): return np.interp(mh,K0,[float(fs[m](g)) for m in K0])
dg=np.r_[np.linspace(0,.3,151),np.linspace(.31,2.2,190)]                       # difference star minus tip
# luminosity function of the upper giant branch: smooth curve through 8 nodes, fitted to the 54 published median corrections
NODE=np.array([0,.06,.15,.35,.8,1.6,2.8,4.8]); fine=np.linspace(0,4.8,4801)
def parts(q):
    lf=np.interp(fine,NODE,np.r_[q,0.]); f=np.exp(lf); F=np.r_[0,np.cumsum((f[1:]+f[:-1])/2)*(fine[1]-fine[0])]; n=np.interp(2.5,fine,F); return f/n,F/n
def pd(N,k,q):
    f0,F0=parts(q); N=int(N);k=int(k); F=np.interp(dg,fine,F0); f=np.interp(dg,fine,f0); R=np.interp(2.5+dg,fine,F0)-1
    n=np.arange(k+1,min(550,N+k)+1)[:,None]
    with np.errstate(divide='ignore',invalid='ignore'):
        l=gammaln(n+1)-gammaln(k+1)-gammaln(n-k)+(k*np.log(F) if k else 0)+(n-k-1)*np.log(np.clip(1-F,1e-300,1))+np.log(f)
        m=N-n+k; lam=n*R; lp=np.where(lam>0,m*np.log(np.where(lam>0,lam,1))-lam-gammaln(m+1),np.where(m==0,0.,-np.inf))
    p=np.exp(l+lp).sum(0); p[~np.isfinite(p)]=0; w=np.gradient(dg); return p/(p*w).sum()
def med(p,q=.5): w=np.gradient(dg); c=np.cumsum(p*w); return float(np.interp(q,c/c[-1],dg))
def pdel(N,k): return pd(N,k,QL)
QL=np.array(json.load(open(DATA+'lf.json'))) if os.path.exists(DATA+'lf.json') else None
class Lik:
    """x = observed star magnitude; model Mth - a(g) + t + delta - sum s eta - shift*eta_s"""
    def __init__(s,use=None,modes=('sRV','sEBV','sdist','sFe','sage','sY'),shift=0.,eshift=0.,resp='S20',eth=.023):
        s.r=[r for r in T if not r['hot'] and (use is None or r['ngc'] in use)]; s.n=len(s.r)
        s.x=np.array([r['ms'] for r in s.r])-shift; s.th=np.array([r['mth'] for r in s.r]); s.mh=np.array([r['mh'] for r in s.r])
        s.sig=np.array([np.sqrt(r['gstat']**2+r['dvar']**2+(.184*r['emh'])**2) for r in s.r])
        s.A=np.array([[r[m] for m in modes] for r in s.r]); s.A=np.c_[s.A,np.full(s.n,eth),np.full(s.n,eshift)] if eshift else np.c_[s.A,np.full(s.n,eth)]
        s.resp=resp; s.gr=np.linspace(-3,4,1401); s.pd=[pdel(r['n'],r['k']) for r in s.r]; w=np.gradient(dg); s.K=[]
        for p,sg in zip(s.pd,s.sig):
            y=(norm.pdf(s.gr[:,None]-dg[None,:],scale=sg)*(p*w)[None,:]).sum(1); s.K.append(np.log(np.maximum(y,1e-60)))
        s.K=np.array(s.K); s.dK=np.gradient(s.K,s.gr,axis=1); s.h=s.gr[1]-s.gr[0]; s.w=w
    def a(s,g): return np.array([dS(m,g) for m in s.mh]) if s.resp=='S20' else .058*g*g*np.ones(s.n)
    def nll(s,off,x=None):
        x=s.x if x is None else x; I=np.arange(s.n); base=x-s.th-off
        def f(e):
            u=(np.clip(base-s.A@e,-2.99,3.98)+3)/s.h; i=u.astype(int); t=u-i; k=s.K[I,i]*(1-t)+s.K[I,i+1]*t; d=s.dK[I,i]*(1-t)+s.dK[I,i+1]*t
            return -2*k.sum()+e@e, 2*(d@s.A)+2*e
        r=minimize(f,s.e0,jac=True,method='L-BFGS-B'); return r.fun
    e0=None
    def fit(s,x=None):
        s.e0=np.zeros(s.A.shape[1]); D=np.linspace(-.35,.45,33); v=np.array([s.nll(d,x) for d in D]); i=int(np.clip(v.argmin(),2,30)); c=CubicSpline(D,v); dd=np.linspace(-.35,.45,3201); vv=c(dd); j=vv.argmin(); ok=dd[vv<vv[j]+1]
        return dd[j],ok[-1]-dd[j],dd[j]-ok[0],float(c(0)-vv[j])
    def lim(s,x=None,gg=np.linspace(0,3,16)):
        s.e0=np.zeros(s.A.shape[1]); v=np.array([s.nll(-s.a(g),x) for g in gg]); c=PchipInterpolator(gg,v); d=np.linspace(0,gg[-1],3001); vv=c(d); j=vv.argmin(); q=vv-vv[j]; h=np.where((d>d[j])&(q>2.71))[0]
        return d[j],(d[h[0]] if len(h) else np.nan),float(vv[0]-vv[j])
    def toys(s,n,seed=1):
        g=np.random.default_rng(seed); o=[]
        cd=[np.cumsum(p*s.w)/np.sum(p*s.w) for p in s.pd]
        for _ in range(n):
            de=np.array([np.interp(g.random(),c,dg) for c in cd]); x=s.th+de+s.sig*g.normal(size=s.n)+s.A@g.normal(size=s.A.shape[1]); o.append(s.lim(x)[1])
        return np.array(o)
def fit_lf():
    ob=sorted(set((n,k,round(d,3)) for n,k,d in [(r['n'],r['k'],r['ms']-r['mt']) for r in T]+[(r['n_non'],r['k_non'],r['ms_non']-r['mt_non']) for r in T])); q0=.262*np.log(10)*(NODE[:-1]-NODE[-1])
    f=lambda q: np.r_[[(med(pd(n,k,q))-d)/max(.0015,.03*d) for n,k,d in ob],np.diff(np.diff(q)/np.diff(NODE[:-1]))*.02]
    q=least_squares(f,q0,diff_step=1e-3).x; json.dump(list(q),open(DATA+'lf.json','w')); print('own minus published medians',np.array([med(pd(n,k,q))-d for n,k,d in ob]).round(3))
if __name__=='__main__' and sys.argv[1:]==['lf']: fit_lf()
elif __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 1000; out=open(LOGS+f'tip_rule_{N}.log','w'); NM=('sRV','sEBV','sFe','sage','sY'); s27,e27,_=shift(G27); s24,e24,_=shift(G24)
    def line(t,L,n):
        f=L.fit(); l=L.lim(); v=L.toys(n) if n else None; s=f'{t:52s} tips {f[0]:+.3f} +{f[1]:.3f} -{f[2]:.3f} ({f[3]:.1f}) | g13 best {l[0]:.2f}, limit {l[1]:.2f}'
        if n: q=[float(np.nanquantile(v,x)) for x in(.16,.5,.84)]; s+=f' | expected without axions 16/50/84 per cent {q[0]:.2f} {q[1]:.2f} {q[2]:.2f} | quoted by the rule {max(l[1],q[0]):.2f} | sets {n}, without a limit {int(np.isnan(v).sum())}'
        print(s,flush=True); out.write(s+'\n'); out.flush()
    for r in('G26','S20'): line(f'published distances, response {r}',Lik(resp=r),N)
    for t,s,e in(('rule, 27 clusters',s27,e27),('24 clusters',s24,e24)):
        for r in('S20','G26'): line(f'{t}, s {s:+.3f} +- {e:.3f}, response {r}',Lik(resp=r,modes=NM,shift=s,eshift=e),N)
    for r in T: r['ms'],r['n'],r['k'],r['dvar']=r['ms_non'],r['n_non'],r['k_non'],r['dmeth']
    line('27 clusters, stars that do not vary, response S20',Lik(modes=NM,shift=s27,eshift=e27),0); out.write('RESULT done\n')
