"""Potential of a pair of stars in QUMOND inside a constant external field. Units G = M = a0 = 1 (length r_M = sqrt(GM/a0)).
one_body: the whole mass in one point, the other star a test body.  two_body: both stars, any mass ratio, direct integration of the
phantom mass on two spherical grids.  Both return the functions phi_l(r) in  Phi = -1/r + sum phi_l(r) P_l(cos theta)."""
import os,sys,time,numpy as np
from numpy.polynomial import legendre as Lg
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
def nu_rar(y): y=np.maximum(y,1e-14);return 1/(-np.expm1(-np.sqrt(y)))
def nu_simple(y): return .5+np.sqrt(.25+1/np.maximum(y,1e-14))
def dnu(nu,y): h=1e-4;return (nu(y*(1+h))-nu(y*(1-h)))/(2*h*y)
def ye_of(nu,ge): return brentq(lambda y:y*nu(y)-ge,1e-4,ge)
def P(l,c): return Lg.legval(c,np.eye(l+1)[l])
def dP(l,c): return Lg.legval(c,Lg.legder(np.eye(l+1)[l])) if l else 0*np.asarray(c)
LR=np.linspace(np.log(1e-3),np.log(3e3),700)
def one_body(nu=nu_rar,ge=1.79,ls=(0,2,4,6,8),nc=128):
    ye=ye_of(nu,ge);u=np.exp(LR)[:,None];c,w=Lg.leggauss(nc);s2=1-c*c
    y=np.sqrt(np.maximum(1/u**4+ye**2-2*ye*c/u**2,1e-12))
    S=dnu(nu,y)/(2*y)*((-4/u**5+4*ye*c/u**3)*(-1/u**2+ye*c)-2*ye**2*s2/u**3)      # div(nu g_N) outside the star
    r=u[:,0];d=LR[1]-LR[0];F=[]
    for l in ls:
        Sl=(2*l+1)/2*(S*P(l,c)*w).sum(1);f1=Sl*r**(l+3);f2=Sl*r**(2.-l)
        I1=np.concatenate([[0],np.cumsum(.5*(f1[1:]+f1[:-1])*d)]);t=np.concatenate([[0],np.cumsum(.5*(f2[1:]+f2[:-1])*d)])
        F.append((r**(-l-1.)*I1+r**l*(t[-1]-t))/(2*l+1))
    F=np.array(F);F[0]-=F[0,-1]+(F[0,-1]-F[0,-2])/d;return np.array(ls),F,ye     # zero at infinity: phi_0 ~ -k/r beyond the grid
class Lone:
    """extra acceleration (beyond Newton and the common background) around one star of mass m alone in the external field, l = 0..24"""
    def __init__(s,nu,ge): s.ls,F,s.ye=one_body(nu,ge,tuple(range(25)),256);s.F=[CubicSpline(LR,f) for f in F];s.dF=[f.derivative() for f in s.F]
    def __call__(s,x,m):
        x=np.asarray(x)/np.sqrt(m);r=np.sqrt((x*x).sum());c=x[2]/r;t=np.log(r);dr=sum(d(t)*P(l,c) for l,d in zip(s.ls,s.dF))/r;dc=sum(f(t)*dP(l,c) for l,f in zip(s.ls,s.F))
        return -dr*x/r-dc*(np.array([0,0,1.])-c*x/r)/r
def zeros(ms,X,ye):
    """points in the plane of the pair where the total Newtonian field vanishes (nu has a cusp there): Newton steps from many starting points"""
    t=np.linspace(0,2*np.pi,49)[:-1];st=[np.array([[0,0]])]
    for m,x in zip(ms,X):
        if m>0: st+=[x[[0,2]]+r*np.sqrt(1/ye)*np.stack([np.sin(t),np.cos(t)],1) for r in (.15,.35,.6,.9,1.3)]
    if min(ms)>0: st.append(X[0][[0,2]]+np.linspace(.05,.95,37)[:,None]*(X[1]-X[0])[[0,2]])
    p=np.concatenate(st)+1e-4
    for _ in range(200):
        g=np.zeros_like(p);g[:,1]=ye;J=np.zeros((len(p),2,2))
        for m,x in zip(ms,X):
            if m>0: d=p-x[[0,2]];r2=(d*d).sum(1)+1e-12;g-=m*d/r2[:,None]**1.5;J-=m*(np.eye(2)/r2[:,None,None]**1.5-3*np.einsum('ni,nj->nij',d,d)/r2[:,None,None]**2.5)
        q=np.linalg.solve(J+1e-12*np.eye(2),g[...,None])[...,0];l=np.linalg.norm(q,axis=1);p=p-q*np.minimum(1,.08/np.maximum(l,1e-12))[:,None]
    ok=(np.linalg.norm(g,axis=1)<1e-9)&np.isfinite(p).all(1);o=[]
    for z in p[ok]:
        if all(np.hypot(*(z-y))>1e-6 for y in o): o.append(z)
    return [np.array([z[0],0,z[1]]) for z in o]
def accel2(m1,u,th,nu,ye,lone,nr=140,nt=64,nf=48,rmin=2e-3,rmax=400.):
    """accelerations of the two stars beyond their mutual Newtonian pull and the common background; star 1 at 0, star 2 at u(sin th,0,cos th).
    Each star's own halo (which cannot push its own star) is taken out and put back from the exact one-star solution.  The rest is integrated on
    spherical grids about both stars; small spheres around the points of zero field are cut out smoothly and integrated on their own grids."""
    m=(m1,1-m1);X=np.array([[0,0,0.],[u*np.sin(th),0,u*np.cos(th)]]);out=np.zeros((2,3));lr=np.linspace(np.log(rmin),np.log(rmax),nr);dl=lr[1]-lr[0]
    def ang(nt,nf):
        c,w=Lg.leggauss(nt);f=(np.arange(nf)+.5)/nf*np.pi;s=np.sqrt(1-c*c)[:,None]                # y -> -y symmetry: half of the azimuth
        return np.stack([s*np.cos(f),s*np.sin(f),np.repeat(c[:,None],nf,1)],-1).reshape(-1,3),np.repeat(w[:,None],nf,1).ravel()*2*np.pi/nf
    def src(ms,R,q):                                                                              # div(nu g_N) for the stars in ms plus the external field
        G=sum(-mi*Ri/qi[...,None]**3 for mi,Ri,qi in zip(ms,R,q) if mi>0);G[...,2]+=ye;y=np.sqrt((G*G).sum(-1))
        JG=sum(-mi*(G/qi[...,None]**3-3*Ri*((Ri*G).sum(-1)/qi**5)[...,None]) for mi,Ri,qi in zip(ms,R,q) if mi>0);return dnu(nu,y)*(G*JG).sum(-1)/np.maximum(y,1e-12)
    cases=[(m,1.)]+[(t,-1.) for t in ((m[0],0),(0,m[1])) if max(t)>0];Zs=[]
    for ms,sg in cases:
        z=zeros(ms,X,ye);L=[]
        for i,p in enumerate(z): d=[np.linalg.norm(p-x) for x,mm in zip(X,m) if mm>0]+[np.linalg.norm(p-q) for j,q in enumerate(z) if j!=i];L.append((p,.35*min(d)))
        Zs.append(L)
    def add(M,R,q):
        for k in (0,1): v=((M/np.maximum(q[k],1e-12)**3)[...,None]*(-R[k])).sum((0,1));v[1]=0;out[k]+=v
    n,wn=ang(nt,nf)
    for g in (0,1):
        for a in np.array_split(lr,max(1,nr//35)):
            r=np.exp(a);x=X[g]+r[:,None,None]*n[None];R=[x-X[0],x-X[1]];q=[np.sqrt((t*t).sum(-1)) for t in R];S=0
            for (ms,sg),L in zip(cases,Zs): S=S+sg*src(ms,R,q)*(1-sum(np.exp(-(((x-p)**2).sum(-1)/h**2)**2) for p,h in L))
            add(S*q[1-g]**4/(q[0]**4+q[1]**4)*(r**3)[:,None]*wn[None]*dl/(4*np.pi),R,q)                  # grad(nu).g_N dV/4pi
    n,wn=ang(32,24);t,w=Lg.leggauss(36);t,w=.5*(t+1),.5*w
    for (ms,sg),L in zip(cases,Zs):
        for p,h in L: rm=2.4*h;r=rm*t**2;x=p+r[:,None,None]*n[None];R=[x-X[0],x-X[1]];q=[np.sqrt((v*v).sum(-1)) for v in R];add(sg*src(ms,R,q)*np.exp(-(r/h)**4)[:,None]*(r*r*2*rm*t*w)[:,None]*wn[None]/(4*np.pi),R,q)
    if m[1]>0: out[0]+=lone(X[0]-X[1],m[1])
    if m[0]>0: out[1]+=lone(X[1]-X[0],m[0])
    return out
def two_body(m1,nu=nu_rar,ge=1.79,ls=(0,2,4,6,8),R=np.geomspace(.12,40,26),nc=6,log=None,**kw):
    """relative acceleration a2-a1 on a grid of separation and angle -> phi_l(r), joined to the one-body solution at both ends"""
    lone=Lone(nu,ge);ye=lone.ye;odd=any(l%2 for l in ls);c,w=Lg.leggauss(2*nc);k=np.ones(2*nc,bool) if odd else c>0;c,w=c[k],w[k]*(1 if odd else 2)
    ar=np.zeros((len(R),len(c)));at=np.zeros_like(ar);bal=0
    for i,u in enumerate(R):
        for j,cc in enumerate(c):
            A=accel2(m1,u,np.arccos(cc),nu,ye,lone,**kw);d=A[1]-A[0];s=np.sqrt(1-cc*cc);ar[i,j]=d@np.array([s,0,cc]);at[i,j]=d@np.array([cc,0,-s])
            bal=max(bal,np.abs(m1*A[0]+(1-m1)*A[1]).max()*u**2) if u<=15 else bal
        if log: print(f'u={u:.2f} radial*u^2',(-ar[i]*u*u).round(4),'balance',round(bal,5),file=log,flush=True)
    s=np.sqrt(1-c*c);al=np.array([(2*l+1)/2*(ar*P(l,c)*w).sum(1) for l in ls])                                   # radial part, l by l
    T=np.array([dP(l,c) for l in ls if l]).T;tl=np.linalg.lstsq(T*(s*np.sqrt(w))[:,None],(at*R[:,None]*np.sqrt(w)).T,rcond=None)[0]     # r a_theta = sin(th) dPhi/dc
    return dict(R=R,c=c,ls=np.array(ls),ar=ar,at=at,al=al,tl=tl,balance=bal,ye=ye)
def join(t,nu=nu_rar,ge=1.79):
    """phi_l on the common grid from a two_body table"""
    ls,F1,_=one_body(nu,ge,tuple(int(l) for l in t['ls']));F=F1.copy();x=np.log(t['R']);lo,hi=x[0],x[-1];k=(LR>lo)&(LR<hi)
    for i,l in enumerate(ls):                                                                   # ratio two-body/one-body, smooth in ln r, 1 at large r
        one=np.interp(x,LR,F1[i])
        if l: r=t['tl'][list(ls[ls>0]).index(l)]/one
        else:                                                                                   # l=0: integrate -a_r from outside
            g=CubicSpline(x,-t['al'][0]*t['R']);G=g.antiderivative();r=(one[-1]-(G(hi)-G(x)))/one
        if l:
            big=np.abs(one)>1e-4*np.abs(F1[i]).max();r=np.where(big,r,r[big][0])
        s=CubicSpline(x,r);F[i]=np.where(k,s(np.clip(LR,lo,hi)),np.where(LR<=lo,r[0],1.))*F1[i]
        if not l: F[i]=np.where(LR<=lo,F1[i]+(one[0]*r[0]-one[0]),F[i])
        j=LR>=hi;F[i]=np.where(j,1+(r[-1]-1)*np.exp(-(LR-hi)),1.)*F[i] if l else F[i]
    return ls,F
def spline(F):
    cs=[CubicSpline(np.arange(len(LR)),f).c for f in F];return np.ascontiguousarray(np.array(cs).transpose(0,2,1)).copy()       # [l][interval][4]
