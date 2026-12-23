"""Third program's own program for the size-against-mass test. No code of the first program used. Closed-form ring area; posterior of f on a grid by importance sampling over (4 coefficients, ln width)
from a mixture of Student-t proposals placed at the best fits for f = 0 ... 1 (so a mode at large f cannot be missed)."""
import os,sys,math; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np; from scipy.optimize import minimize; import third_sample as A
H=os.path.dirname(os.path.abspath(__file__)); rng=np.random.default_rng(2412)
SAT=((1.24,1.53,.10),(1.53,1.95,1.5),(1.95,2.03,.10),(2.03,2.27,.50))
def vis(r,q):
    x=(1-1/r**2)/np.maximum(1-q*q,1e-12); return np.where(x>=1,1.,2/np.pi*np.arcsin(np.sqrt(np.clip(x,0,1))))
def gain(q,zones=None,op=None,ri=1.24,ro=2.27,slant=False):
    """ln of apparent size over bare size; zones: normal optical depths; or one ring with blocked share op (slant: op is for face-on view)"""
    q=np.atleast_1d(np.maximum(q,1e-4)); s=np.zeros(len(q))
    for a,b,t in (zones or ((ri,ro,None),)):
        if b<=a: continue
        o=1-np.exp(-t/q) if t is not None else (1-(1-op)**(1/q) if slant and op<1 else op*np.ones(len(q)))
        e=np.linspace(a,b,81); m=(e[1:]+e[:-1])/2; s+=2*q*o*(m[None,:]*vis(m[None,:],q[:,None])).sum(1)*(e[1]-e[0])
    return .5*np.log1p(s)
def dirs(n=60,lo=20.,hi=90.):
    """axis ratio |sin B| for spin directions with tilt between lo and hi degrees, isotropic inside; n equal-weight nodes"""
    y=rng.uniform(math.cos(math.radians(hi)),math.cos(math.radians(lo)),200000) if hi>lo else np.full(200000,math.cos(math.radians(lo)))
    z=np.sqrt(1-y*y)*np.abs(np.cos(rng.uniform(0,2*np.pi,len(y)))); return np.quantile(z,(np.arange(n)+.5)/n)
ff=np.linspace(0,1,1001)
def lse(a,ax): m=a.max(ax,keepdims=True); return (m+np.log(np.exp(a-m).sum(ax,keepdims=True))).squeeze(ax)
def post(y,X,se,D,elig=None,cp=None,lzr=0.,n=5000,s_fix=None,noring=None):
    """returns grid posterior. D: K nodes or N x K; elig: False -> planet cannot have the ring (f has no effect); cp=(mean,sd) normal prior on coefficients; lzr = ln(Z1/Z0) selection"""
    N,k=X.shape; D=np.broadcast_to(np.atleast_2d(D),(N,np.shape(D)[-1])); el=np.ones(N,bool) if elig is None else np.asarray(elig)
    def parts(T):
        s=np.sqrt(np.exp(2*T[:,k])[:,None]+se[None,:]**2); r=y[None,:]-T[:,:k]@X.T; l0=-.5*(r/s)**2-np.log(s); l1=np.empty_like(l0)
        for i in range(N): l1[:,i]=l0[:,i] if not el[i] else np.log(np.exp(-.5*((r[:,i,None]-D[i][None,:])/s[:,i,None])**2).mean(1)+1e-300)-np.log(s[:,i])
        pr=np.where((T[:,k]>math.log(.01))&(T[:,k]<math.log(.4)),0.,-1e9)
        if cp is not None: pr=pr-.5*(((T[:,:k]-cp[0])/cp[1])**2).sum(1)
        return l0,l1,pr
    def nl(t,f): l0,l1,pr=parts(t[None,:]); w=np.logaddexp(math.log(1-f+1e-300)+l0,math.log(f+1e-300)+l1); return -(w.sum()+pr[0]) 
    c0=np.linalg.lstsq(X,y,rcond=None)[0]; T=[];mods=[]
    for f in (0,.03,.1,.3,.7,.97):
        bs=min((minimize(nl,np.r_[c0-np.eye(k)[0]*d,l],args=(f,),method='BFGS',options=dict(maxiter=60)) for d in (0,.25) for l in (-2.4,)),key=lambda o:o.fun)
        C=bs.hess_inv; C=(C+C.T)/2+1e-7*np.eye(k+1); mods.append((bs.x,np.linalg.cholesky(C*1.6)))
    for m,L in mods: z=rng.normal(size=(n,k+1)); w=np.sqrt(5/rng.chisquare(5,n))[:,None]; T.append(m+(z*w)@L.T)
    T=np.concatenate(T); q=[]
    for m,L in mods: u=np.linalg.solve(L,(T-m).T); q.append(-.5*(5+k+1)*np.log1p((u**2).sum(0)/5)-np.log(np.diag(L)).sum())
    lq=lse(np.array(q),0); LL=np.empty(len(ff)); ess=[]
    l0,l1,pr=parts(T); d=np.exp(np.clip(l1-l0,-600,600)); b=l0.sum(1)+pr-lq; keep=b+np.log1p(np.clip(d-1,0,None)).sum(1)>-1e8; d,b=d[keep],b[keep]; ne=el.sum()
    for j,f in enumerate(ff): v=b+np.log(1-f+f*d).sum(1); m=v.max(); w=np.exp(v-m); LL[j]=m+math.log(w.sum()); ess.append(w.sum()**2/(w*w).sum())
    LL-=ne*np.log((1-ff)+ff*math.exp(lzr)) ; p=np.exp(LL-LL.max()); c=np.cumsum(p)-p/2; c/=p.sum(); return dict(p=p,L=LL,med=float(np.interp(.5,c,ff)),u95=float(np.interp(.95,c,ff)),u90=float(np.interp(.9,c,ff)),u99=float(np.interp(.99,c,ff)),ess=min(ess[:300]),big=float(p[ff>.5].sum()/p.sum()))
def dm(x,lnF=True):
    M=np.log10([p['M'] for p in x]); F=np.log(np.array([p['F'] for p in x])/10); X=np.c_[np.ones(len(x)),M,M**2]; return np.c_[X,F] if lnF else X
def yz(x): return np.log([p['R'] for p in x]),np.maximum([p['er'] for p in x],.02)
def out(t,r): print('%-78s best %.3f median %.3f 95%% %.3f 99%% %.3f | f>0.5 %.0e ess %.0f'%(t,ff[np.argmax(r['p'])],r['med'],r['u95'],r['u99'],r['big'],r['ess']),flush=True); return r['u95']
