"""own astrometric orbit fitter: along-scan positions per transit, linear part solved exactly, period search as in the Gaia pipeline (circular, steps in frequency)"""
import numpy as np
from scipy.optimize import least_squares
def transits(e):
    """one mean per transit (used CCDs, median-clipped)"""
    out=[]
    for t in np.unique(e[:,0]):
        k=(e[:,0]==t)&(e[:,6]>0)&np.isfinite(e[:,2])&np.isfinite(e[:,3]); a=e[k]
        if len(a)<3: continue
        m=np.median(a[:,2]); s=max(1.4826*np.median(abs(a[:,2]-m)),np.median(a[:,3]),.03); a=a[abs(a[:,2]-m)<4*s]
        if len(a)<3: continue
        w=1/a[:,3]**2; out.append((a[:,1].mean(),(w*a[:,2]).sum()/w.sum(),max(w.sum()**-.5,a[:,2].std(ddof=1)/len(a)**.5),np.radians(a[:,4].mean()),a[0,5]))
    return np.array(out).T   # t,w,s,psi,plxfactor
def kep(M,e):
    M=np.mod(M+np.pi,2*np.pi)-np.pi; E=M+e*np.sin(M)
    for _ in range(30):
        d=(E-e*np.sin(E)-M)/(1-e*np.cos(E)); E=E-np.clip(d,-1,1)
        if np.max(abs(d))<1e-11: break
    return E
def base(t,psi,pf,acc=0):
    s,c=np.sin(psi),np.cos(psi); y=t/365.25; B=[s,c,pf,s*y,c*y]
    if acc: B+=[s*y*y,c*y*y]
    return np.array(B).T
def orb(t,psi,f,e,m0):
    E=kep(2*np.pi*(t*f)-m0,e); X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); s,c=np.sin(psi),np.cos(psi)
    return np.array([X*c,X*s,Y*c,Y*s]).T   # columns A,B,F,G  (dec: AX+FY, ra: BX+GY)
class Star:
    def __init__(z,t,w,s,psi,pf,jit=0.): z.t,z.w,z.s0,z.psi,z.pf=t,w,s,psi,pf; z.n=len(t); z.setj(jit)
    def setj(z,j): z.jit=j; z.s=np.sqrt(z.s0**2+j**2)
    def lin(z,B): A=B/z.s[:,None]; b=z.w/z.s; x,_,_,_=np.linalg.lstsq(A,b,rcond=None); return x,b-A@x
    def B(z,p,acc=0): return np.hstack([base(z.t,z.psi,z.pf,acc)]+[orb(z.t,z.psi,*p[3*k:3*k+3]) for k in range(len(p)//3)])
    def chi2(z,p,acc=0): return (z.lin(z.B(p,acc))[1]**2).sum()
    def lnL(z,p,acc=0): return -.5*z.chi2(p,acc)-np.log(z.s).sum()
    def pg(z,p=(),fr=None,acc=0,add=None):
        """chi2 gain of a circular orbit at each frequency, on top of model p"""
        B=z.B(p,acc) if add is None else add; Q,_=np.linalg.qr(B/z.s[:,None]); r=z.w/z.s; r=r-Q@(Q.T@r); g=np.empty(len(fr)); s,c=np.sin(z.psi)/z.s,np.cos(z.psi)/z.s
        for k in range(0,len(fr),1500):
            a=2*np.pi*np.outer(fr[k:k+1500],z.t); C,S=np.cos(a),np.sin(a); H=np.stack([C*c,C*s,S*c,S*s],2); H=H-np.einsum('ij,fjk->fik',Q,np.einsum('ij,fik->fjk',Q,H))
            N=np.einsum('fij,fik->fjk',H,H)+1e-10*np.eye(4); b=np.einsum('fij,i->fj',H,r); g[k:k+1500]=np.einsum('fj,fj->f',b,np.linalg.solve(N,b[...,None])[...,0])
        return g
    def refine(z,p,free=None,acc=0,emax=.97):
        p=np.array(p,float); n=len(p)//3; T=2000.
        def res(q):
            q=q.copy(); q[0::3]/=T; return z.lin(z.B(q,acc))[1]
        x0=p.copy(); x0[0::3]*=T; lo=np.tile([T/20000,0,-50],n); hi=np.tile([T,emax,50],n)
        x0=np.clip(x0,lo+1e-9,hi-1e-9)
        try: r=least_squares(res,x0,bounds=(lo,hi),x_scale=np.tile([.02,.1,.3],n),max_nfev=60)
        except Exception: return p,1e99
        q=r.x.copy(); q[0::3]/=T; return q,2*r.cost
    def add(z,p,f,acc=0,es=(.05,.35,.65),nm=6,joint=True):
        """best Kepler orbit near frequency f on top of p"""
        best=(None,1e99); c=[]
        for e in es:
            for m in np.arange(nm)*2*np.pi/nm: q=np.r_[p,f,e,m]; c.append((z.chi2(q,acc),tuple(q)))
        for _,q in sorted(c)[:3]:
            r=z.refine(q,acc=acc)
            if r[1]<best[1]: best=r
        return best
    def fitjit(z,p,acc=0):
        """jitter by maximum likelihood for a fixed shape"""
        from scipy.optimize import minimize_scalar
        def g(l): z.setj(np.exp(l)); return -z.lnL(p,acc)
        r=minimize_scalar(g,bounds=(np.log(.003),np.log(3)),method='bounded'); z.setj(np.exp(r.x)); return z.jit
def FR(fmax=.34,df=6e-5): return np.arange(1/20000.,fmax,df)
def cam(A,B,F,G):
    """Thiele-Innes to a, i, node, omega (node = the one below 180)"""
    u=(A*A+B*B+F*F+G*G)/2; v=A*G-B*F; a=np.sqrt(u+np.sqrt(max(u*u-v*v,0))); i=np.degrees(np.arccos(np.clip(v/a**2,-1,1)))
    s,d=np.arctan2(B-F,A+G),np.arctan2(-B-F,A-G); O=np.degrees((s-d)/2)%360; w=np.degrees((s+d)/2)%360
    if O>=180: O-=180; w=(w+180)%360
    return a,i,O,w
def pars(z,p):
    x,r=z.lin(z.B(p)); out=[]
    for k in range(len(p)//3): out.append((1/p[3*k],p[3*k+1])+cam(*x[5+4*k:9+4*k]))
    return x[:5],out,(r**2).sum()
