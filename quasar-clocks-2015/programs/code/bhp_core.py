import numpy as np,csv,json,os
from scipy.optimize import minimize
SEG=[(56860.,58868.),(58868.,63000.)]
def ephem(): return {int(e['n']):{k:(float(v) if k not in('name','panel','label') else v) for k,v in e.items()} for e in csv.DictReader(open('data/ephem.csv'))}
def zs(): return {int(l.split('\t')[0]):float(l.split('\t')[4]) for l in open('data/graham15.tsv') if l[:8].strip().isdigit()}
def old(n,O=None):
    O=O or json.load(open('data/oldpts.json')); P=sorted(O[str(n)]); out=[]
    e=ephem_cache()[n]; dx=e['px_day']; dy=e['px_mmag']/1e3
    for sv in 'CL':
        Q=[p for p in P if p[3]==sv]; used=[False]*len(Q)
        for i,p in enumerate(Q):
            if used[i]: continue
            g=[j for j in range(i,min(i+40,len(Q))) if not used[j] and Q[j][0]-p[0]<2.6*dx and abs(Q[j][1]-p[1])<3.1*dy]
            for j in g: used[j]=True
            out.append((np.mean([Q[j][0] for j in g]),np.mean([Q[j][1] for j in g]),0 if sv=='C' else 1))
    a=np.array(sorted(out)); return a[:,0],a[:,1],a[:,2].astype(int)
_E={}
def ephem_cache():
    if not _E: _E.update(ephem())
    return _E
def cov(t,s,tau,kind='drw'):
    d=np.abs(t[:,None]-t[None,:])
    if kind=='drw': return s*s*np.exp(-d/tau)
    r=np.sqrt(3)*d/tau; return s*s*(1+r)*np.exp(-r)
def gls(L,H,y):
    u=np.linalg.solve(L,H); v=np.linalg.solve(L,y); A=u.T@u; Ci=np.linalg.inv(A+1e-12*np.eye(len(A))); p=Ci@(u.T@v); r=v-u@p
    return p,Ci,float(r@r),float(np.linalg.slogdet(A)[1])
def offs(k): u=np.unique(k); return (k[:,None]==u[None,:]).astype(float)
def fitnoise(t,y,e,k,grp,z,H=None,fast=False):
    """k: zero-point id, grp: jitter id per point. REML with priors. returns s,tau,jit[]"""
    H=offs(k) if H is None else H; ng=grp.max()+1; d=np.abs(t[:,None]-t[None,:]); lt0=np.log(250*(1+z))
    def nll(p):
        s,tau=np.exp(p[0]),np.exp(p[1]); j=np.exp(p[2:])
        try: L=np.linalg.cholesky(s*s*np.exp(-d/tau)+np.diag(e*e+j[grp]**2))
        except Exception: return 1e9
        _,_,c,ld=gls(L,H,y); return .5*c+np.log(np.diag(L)).sum()+.5*ld+.5*((p[0]-np.log(.1))/.6)**2+.5*(p[1]-lt0)**2+.5*((p[2:]-np.log(.02))**2).sum()
    q=minimize(nll,[np.log(max(.03,min(.3,np.std(y)))),lt0]+[np.log(.02)]*ng,method='Nelder-Mead',options=dict(maxfev=90 if fast else 220,xatol=.03,fatol=.05))
    return np.exp(q.x[0]),np.exp(q.x[1]),np.exp(q.x[2:])
def chol(t,e,grp,n): s,tau,j=n; return np.linalg.cholesky(cov(t,s,tau)+np.diag(e*e+j[grp]**2))
def draws(t,y,k,z,P,tm,rng,nd=200,fast=False):
    """prediction draws (freq, a, b relative to phase zero at tm, brighter = positive a)"""
    e=np.full(len(t),.005); ang=lambda f: 2*np.pi*f*(t-tm); grp=k-k.min() if len(np.unique(k))>1 else np.zeros(len(t),int)
    H0=np.c_[offs(k),-np.cos(ang(1/P)),-np.sin(ang(1/P))]; n=fitnoise(t,y,e,k,grp,z,H0,fast); L=chol(t,e,grp,n)
    T=np.ptp(t); fs=1/P+np.linspace(-.5,.5,41)/T; fs=fs[fs>.3/T]; ll=[];S=[]
    for f in fs:
        H=np.c_[offs(k),-np.cos(ang(f)),-np.sin(ang(f))]; p,C,c,ld=gls(L,H,y); ll.append(-.5*c-.5*ld); S.append((p[-2:],C[-2:,-2:]))
    w=np.exp(np.array(ll)-max(ll)); w/=w.sum(); i=rng.choice(len(fs),nd,p=w); df=fs[1]-fs[0]
    ab=np.array([rng.multivariate_normal(*S[j]) for j in i]); return np.c_[fs[i]+rng.uniform(-.5,.5,nd)*df,ab],n
def seg_ab(t,y,e,k,grp,noise,P,tm):
    out=[]
    for lo,hi in SEG:
        m=(t>=lo)&(t<hi)
        for u in np.unique(k[m]):
            if (m&(k==u)).sum()<4: m&=(k!=u)
        if m.sum()<12: out.append(None); continue
        T,Y,K=t[m],y[m],k[m]; L=chol(T,e[m],grp[m],noise); x=2*np.pi*(T-tm)/P
        p,C,c,_=gls(L,np.c_[offs(K),-np.cos(x),-np.sin(x)],Y); out.append(dict(ab=p[-2:],C=C[-2:,-2:],t=T,n=int(m.sum()),chi=c/max(1,m.sum()-len(p))))
    return out
def kappa(D,T,P,tm):
    """mean over draws and epochs of cos(phase of draw - published phase)"""
    x=2*np.pi*(T-tm)/P; f,a,b=D.T; ph=2*np.pi*f[:,None]*(T-tm)[None,:]-np.arctan2(b,a)[:,None]; return float(np.cos(ph-x[None,:]).mean())
def share(rows,rot=None):
    """rows: list of (obj index, ab, C, A, kappa)"""
    num=den=0.
    for i,ab,C,A,k in rows:
        if k<.1: continue
        c,s=(1,0) if rot is None else (np.cos(rot[i]),np.sin(rot[i])); a=c*ab[0]+s*ab[1]; v=c*c*C[0,0]+s*s*C[1,1]+2*c*s*C[0,1]; s2=v/A**2+.04; num+=k*a/A/s2; den+=k*k/s2
    return num/den if den else np.nan
def pack(rows): return np.array([[i,ab[0],ab[1],C[0,0],C[1,1],C[0,1],A,k] for i,ab,C,A,k in rows if k>=.1])
def null1(R,n,rng,no):
    ps=rng.uniform(0,2*np.pi,(n,no)); c=np.cos(ps[:,R[:,0].astype(int)]); s=np.sin(ps[:,R[:,0].astype(int)]); a=c*R[:,1]+s*R[:,2]; v=c*c*R[:,3]+s*s*R[:,4]+2*c*s*R[:,5]; s2=v/R[:,6]**2+.04; k=R[:,7]
    return (k*a/R[:,6]/s2).sum(1)/(k*k/s2).sum(1)
