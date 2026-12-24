"""Distribution-function model of the innermost arcseconds of omega Cen (program A).
Potential: King cluster (centre = 0) + dark Plummer sphere (M, a; a->0 is a point mass).
f(E) = exp(-E/s2)-exp(-Et/s2) for 0<E<Et ; f = f(0)*A*(1+|E|/s2)^p for E<0 (bound to the dark body): cusp r^-(3/2+p).
Units: km/s, pc, Msun. v2D and R in projection; everything is conditional on R (star counts are not used)."""
import numpy as np
G=4.30091e-3
def king_phi(W0,rc,rmax=60.,n=6000):
    # Poisson for King DF; returns r, Phi(r)/s2 with Phi(0)=0
    from scipy.special import erf
    rho=lambda W: np.where(W>0,np.exp(np.clip(W,0,None))*erf(np.sqrt(np.clip(W,0,None)))-np.sqrt(4*np.clip(W,0,None)/np.pi)*(1+2*np.clip(W,0,None)/3),0.)
    r=np.concatenate([[0],np.geomspace(1e-3,rmax,n)])/rc; W=np.zeros(n+1); W[0]=W0; dW=0.; m=0.
    for i in range(1,n+1):
        h=r[i]-r[i-1]; g=lambda x: float(rho(np.array(x)))/float(rho(np.array(W0)))
        mm=m+9*g(W[i-1])*(r[i]**3-r[i-1]**3)/3; Wn=W[i-1]-0.5*h*((m/r[i-1]**2 if i>1 else 0)+mm/r[i]**2)
        W[i]=Wn; m=mm
        if Wn<=0: W[i:]=0; break
    return r*rc,W0-W
class Model:
    def __init__(s,vesc=62.,W0=6.,rc=4.1,d=5.43,p=0.,A=1.,vmax=260.):
        s.Et=vesc**2/2; s.s2=s.Et/W0; s.d=d; s.p=p; s.A=A; s.asec=d*1e3*np.pi/180/3600
        s.rK,s.phK=king_phi(W0,rc); s.phK=s.phK*s.s2
        # F(w)=2*int_0^inf f(w+vz^2/2)dvz on a grid of w (stretched for w<0)
        s.wneg=-np.geomspace(1e-2,3e6,500)[::-1]; s.w=np.concatenate([s.wneg,np.linspace(0,s.Et,400)])
        x,wt=np.polynomial.legendre.leggauss(200); u=(x+1)/2
        vm=np.sqrt(2*(s.Et-s.w)); vz=vm[:,None]*u[None,:]; s.F=2*np.sum(s.f(s.w[:,None]+vz**2/2)*wt/2,axis=1)*vm
        s.v=np.arange(1.,vmax,2.)       # bin centres, 2 km/s
        z=np.geomspace(1e-4,40.,260); s.z=z; s.dz=np.gradient(z)
    def f(s,E):
        f0=1-np.exp(-s.Et/s.s2)
        return np.where(E<0,f0*s.A*(1+np.clip(-E,0,None)/s.s2)**s.p,np.clip(np.exp(-np.clip(E,0,None)/s.s2)-np.exp(-s.Et/s.s2),0,None))
    def pot(s,r,M,a): return np.interp(r,s.rK,s.phK)-G*M/np.sqrt(r*r+a*a)
    def table(s,M,a,Ras):
        """p(v2D|R) per km/s for each R (arcsec)"""
        out=np.empty((len(Ras),len(s.v)))
        for i,R in enumerate(Ras):
            r=np.hypot(R*s.asec,s.z); ph=s.pot(r,M,a); w=ph[:,None]+s.v[None,:]**2/2
            g=np.interp(w,s.w,s.F,right=0.); n=2*np.pi*s.v*np.sum(g*s.dz[:,None],axis=0)*2; out[i]=n
        out/=out.sum(1,keepdims=True)*2.; return out
    def with_los(s,M,a,R,v2,vz,evz,ev2=0.):
        """density in (v2D,vz) at one star: p(v2,vz|R)"""
        r=np.hypot(R*s.asec,s.z); ph=s.pot(r,M,a); k=np.linspace(-3,3,13); g=np.exp(-k*k/2); g/=g.sum()
        E=ph[:,None]+v2**2/2+(vz+k[None,:]*evz)**2/2; num=2*np.pi*v2*np.sum(np.sum(s.f(E)*(E<s.Et)*g,1)*s.dz)*2
        w=ph[:,None]+s.v[None,:]**2/2; den=2.*np.sum(2*np.pi*s.v*np.sum(np.interp(w,s.w,s.F,right=0.)*s.dz[:,None],axis=0)*2)
        return num/den
