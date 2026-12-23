"""Fits of bare and ringed transits to one planet's folded light curve, following RULE.md."""
import numpy as np,sys,os,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import ringlib as R
from scipy.interpolate import CubicSpline
QS=np.arange(.05,1,.1); DS=np.radians(np.arange(-82.5,90,15.))
def weights(tmin=20.,n=400000,QS=QS,nd=len(DS)):
    v=np.random.default_rng(0).normal(size=(n,3)); v/=np.linalg.norm(v,axis=1)[:,None]; v=v[np.abs(v[:,1])<np.cos(np.radians(tmin))]
    q=np.abs(v[:,2]); d=np.arctan(-v[:,0]/v[:,1]); H,_,_=np.histogram2d(q,d,bins=[np.linspace(0,1,len(QS)+1),np.linspace(-np.pi/2,np.pi/2,nd+1)]); return H/H.sum()
WG=weights()
class Curve:
    """groups: list of (t, y, sig, exposure+bin width in days); t relative to mid transit"""
    def __init__(s,groups,P,T14,W): s.g=groups; s.P=P; s.T=T14; s.W=W; s.y=np.concatenate([g[1] for g in groups]); s.e=np.concatenate([g[2] for g in groups]); T=T14; s.x=np.unique(np.r_[-W-.3,-W-.03,np.linspace(-.72*T,-.24*T,96),np.linspace(-.24*T,.24*T,40),np.linspace(.24*T,.72*T,96),np.linspace(-W,-.72*T,16),np.linspace(.72*T,W,16),W+.03,W+.3]); s.x=s.x[(np.abs(s.x)<=W+.031)|(np.abs(s.x)>W+.29)]
    def model(s,p,N,sc):
        k,b,lr,u1,u2,t0=np.exp(p[0]),p[1],p[2],p[3],p[4],p[5]; X,Y=R.path(s.x,s.P,b,lr); f=1-R.raw(X,Y,k/sc,u1,u2,N); A=CubicSpline(s.x,f).antiderivative(); o=[]
        for t,_,_,w in s.g: a=np.clip(t-t0-w/2,s.x[0],s.x[-1]); c=np.clip(t-t0+w/2,s.x[0],s.x[-1]); o.append((A(c)-A(a))/(c-a))
        return np.concatenate(o)
STEP=np.array([1e-3,4e-3,4e-3,1e-2,1e-2,2e-5])
class Prior:
    def __init__(s,u,lr=None,slr=9.): s.m=np.array([0,0,0 if lr is None else lr,u[0],u[1],0]); s.s=np.array([1e9,1e9,9. if lr is None else slr,.1,.1,1e9])
    def r(s,p): return (p-s.m)/s.s
def fit(C,N,sc,p,pr,it=9,y=None,e=None,tol=.02):
    """damped Gauss-Newton; returns p, chi2 total (data+prior), whitened Jacobian, residual"""
    y=C.y if y is None else y; e=C.e if e is None else e; lam=1e-3
    def res(p): return np.r_[(y-C.model(p,N,sc))/e,-pr.r(p)]
    def lim(p): p=p.copy(); p[1]=abs(p[1]); p[1]=min(p[1],1+.95*np.exp(p[0])); p[3]=np.clip(p[3],-.2,1.); p[4]=np.clip(p[4],-.4,.8); p[2]=np.clip(p[2],-7,5); p[0]=np.clip(p[0],-6,-.7); return p
    p=lim(np.array(p,float)); r=res(p); c=r@r; J=None
    for i in range(it):
        J=np.empty((len(r),6))
        for j in range(6): d=p.copy(); d[j]+=STEP[j]; J[:,j]=(r-res(d))/STEP[j]
        H=J.T@J; g=J.T@r; ok=False
        for _ in range(5):
            dp=np.linalg.solve(H+lam*np.diag(np.diag(H)+1e-9),g); dp[1]=np.clip(dp[1],-.25,.25); dp[0]=np.clip(dp[0],-.2,.2); q=lim(p+dp); r2=res(q); c2=r2@r2
            if c2<c: ok=True; lam=max(lam/6,1e-7); break
            lam*=8
        if not ok: break
        dc=c-c2; p,r,c=q,r2,c2
        if dc<tol: break
    return p,c,J,r
def bare(C,p0,pr,y=None,e=None,bs=(.1,.45,.75,.95)):
    best=None
    for b in bs:
        p=np.array(p0,float); p[1]=b; f=fit(C,R.PL,1.,p,pr,14,y,e)
        if best is None or f[1]<best[1]-1e-6: best=f
    return best
CACHE={}
def geo(zones,q,d):
    key=(zones,round(q,4),round(d,4))
    if key not in CACHE: N=R.nodes(zones,q,d); CACHE[key]=(N,np.sqrt(R.area(N)))
    return CACHE[key]
def grid(C,pb,pr,zones,y=None,e=None,QS=QS,DS=DS,keep=False):
    """chi2 of the ringed fit on the grid of axis ratio and position angle, started from the neighbour's solution"""
    X=np.empty((len(QS),len(DS))); PG=np.empty((len(QS),len(DS),6)); DD=[]
    for j,d in enumerate(DS):
        p=pb.copy()
        for i,q in enumerate(QS):
            N,sc=geo(zones,q,d); f=fit(C,N,sc,p,pr,14,y,e,.01)
            if i%3==2 or (i and f[1]>X[i-1,j]+2): 
                g=fit(C,N,sc,pb,pr,14,y,e,.01); f=g if g[1]<f[1] else f
            X[i,j]=f[1]; PG[i,j]=f[0]; p=f[0]
            if keep: DD.append((i,j,f[2],f[3]))
    return X,PG,DD

def pair(C,p,pr,zones):
    """bare fit and ring grid on equal terms: the bare fit is repeated from the best ring solutions"""
    b=bare(C,p,pr); X,PG,_=grid(C,b[0],pr,zones); o=np.argsort(X.ravel())[:4]; b0=b
    for k in o:
        f=fit(C,R.PL,1.,PG.reshape(-1,6)[k],pr,16,tol=.01)
        if f[1]<b[1]-1e-6: b=f
    if b[1]<b0[1]-.5:
        X2,P2,_=grid(C,b[0],pr,zones); m=X2<X; X=np.where(m,X2,X); PG=np.where(m[...,None],P2,PG)
    return b,X,PG
