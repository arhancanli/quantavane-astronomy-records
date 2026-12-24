"""Referee's own model of the heart of omega Cen (no code shared with the lane).
Stars that come from the cluster (0<E<Et): lowered isothermal. Stars bound to the dark body (E<0): piecewise constant f(E) with FREE
non-negative weights (Schwarzschild style, EM), so no cusp slope is assumed. Dark body: Plummer, Jaffe (r^-2 cusp) or point.
Likelihood of v2D (and vz where measured) given projected radius; foreground with its own line-of-sight law."""
import numpy as np
from scipy.special import ive
G=4.30091e-3; D=5.43; PC=D*1e3/206264.806; KM=4.74047*D
RG=np.geomspace(.004,13.,42)                 # arcsec
VG=np.arange(1.,262.,2.5)
ZG=np.geomspace(5e-5,40.,84); WZ=np.gradient(ZG)*2
EB=np.array([0,250,700,1400,2300,3500,5000,7000,10000,16000,40000,1e9])   # |E| edges (km/s)^2
EC=np.array([.8,1.8,2.7,4.6]); EE_=np.array([1.3,2.25,3.6])               # error classes
SM=[]
for e in EC:
    k=(VG[:,None]/e**2)*np.exp(-(VG[:,None]-VG[None,:])**2/2/e**2)*ive(0,VG[:,None]*VG[None,:]/e**2); k/=np.maximum(k.sum(0,keepdims=True),1e-30); SM.append(k)
GX,GW=np.polynomial.legendre.leggauss(48)
class Cluster:
    def __init__(s,vesc,sig,b=6.):
        s.Et=vesc**2/2; s.s2=sig**2; s.b=b; s.W0=s.Et/s.s2; s.f0=1-np.exp(-s.W0)
        s.w=np.concatenate([-np.geomspace(1e-2,5e6,400)[::-1],np.linspace(0,s.Et,260)]); cut=np.exp(-s.W0)
        vm=np.sqrt(2*(s.Et-s.w)); vb=np.sqrt(np.maximum(-2*s.w,0)); q=vb[:,None]+(vm-vb)[:,None]*(GX+1)/2
        g=(np.exp(-np.maximum(s.w[:,None]+q*q/2,0)/s.s2)-cut)
        s.F=(g*GW).sum(1)*(vm-vb)                      # 2*int over vz  (GW sums to 2 -> factor .5*2)
        s.rho=4*np.pi*(q*q*g*GW/2).sum(1)*(vm-vb)
    def phi(s,r): return s.Et*(1-1/np.sqrt(1+(r/s.b)**2))
def dark(r,M,a,shape):
    if shape=='plummer': return -G*M/np.sqrt(r*r+a*a)
    if shape=='jaffe': return -G*M/a*np.log1p(a/r)      # a = half-mass radius
    if shape=='hernquist': return -G*M/(r+a)
def tables(cl,M,a,shape,M2=0.,a2=1.85):
    """T[R,v,comp] = p-density*N, N[R,comp]; comp 0 = cluster, 1.. = energy bins"""
    r=np.hypot(RG[:,None]*PC,ZG[None,:]); ph=cl.phi(r)+dark(r,M,a,shape)+G*M2*(1/a2-1/np.hypot(r,a2))
    w=ph[:,:,None]+VG**2/2; K=len(EB); T=np.empty((len(RG),len(VG),K)); N=np.empty((len(RG),K))
    T[:,:,0]=np.einsum('rzv,z->rv',np.interp(w,cl.w,cl.F,right=0.),WZ); N[:,0]=np.interp(ph,cl.w,cl.rho,right=0.)@WZ
    for k in range(1,K):
        up=np.sqrt(np.maximum(2*(-EB[k-1]-w),0))-np.sqrt(np.maximum(2*(-EB[k]-w),0)); T[:,:,k]=2*cl.f0*np.einsum('rzv,z->rv',up,WZ)
        N[:,k]=4*np.pi/3*cl.f0*(np.maximum(2*(-EB[k-1]-ph),0)**1.5-np.maximum(2*(-EB[k]-ph),0)**1.5)@WZ
    T*=2*np.pi*VG[None,:,None]; return T,N
FA=1/3.0857e13*3.15576e7/KM*1e3            # (km/s)^2/pc -> 1e-3 mas/yr^2
def gor(r,M,a,shape):                       # acceleration of the dark body divided by r
    if shape=='plummer': return G*M/(r*r+a*a)**1.5
    if shape=='jaffe': return G*M/(r*r*(r+a))
    return G*M/(r*(r+a)**2)
def smear(T): return np.stack([np.einsum('ov,rvk->rok',S,T) for S in SM])   # [class,R,v,K]
class Data:
    """stars + centres: precomputed interpolation"""
    def __init__(s,x,y,v,e,cen,prior,bgd,los=(),lbg=1.2e-4,own=None):
        s.n=len(x); s.cen=cen; s.lp=-prior*(cen**2).sum(1)/2 if own is None else own; s.x,s.y,s.v=x,y,v
        R=np.hypot(x[None,:]-cen[:,:1],y[None,:]-cen[:,1:]).clip(RG[0],RG[-1]*.999); s.R=R
        lr=(np.log(R)-np.log(RG[0]))/(np.log(RG[1])-np.log(RG[0])); s.ir=lr.astype(int).clip(0,len(RG)-2); s.fr=(lr-s.ir).astype(np.float32)
        vv=((v-VG[0])/(VG[1]-VG[0])).clip(0,len(VG)-1.001); s.iv=vv.astype(int); s.fv=(vv-s.iv).astype(np.float32); s.ic=np.searchsorted(EE_,e); s.bg=bgd(v).astype(np.float32); s.los=list(los); s.lbg=lbg; s.acc={}
    def comps(s,cl,TS,N,phf,gf=None):
        ic=s.ic[None,:]; iv=s.iv[None,:]; fr=s.fr[...,None]; fv=s.fv[None,:,None]
        Q=(1-fr)*((1-fv)*TS[ic,s.ir,iv]+fv*TS[ic,s.ir,iv+1])+fr*((1-fv)*TS[ic,s.ir+1,iv]+fv*TS[ic,s.ir+1,iv+1])
        n=(1-fr)*N[s.ir]+fr*N[s.ir+1]; bg=np.broadcast_to(s.bg,s.R.shape).copy()
        for (i,vz,ez) in s.los:      # joint density in (v2,vz)
            r=np.hypot(s.R[:,i,None]*PC,ZG[None,:]); ph=phf(r); h=np.linspace(-3,3,13); g=np.exp(-h*h/2); g/=g.sum(); vt=s.v[i]
            E=ph[:,:,None]+vt**2/2+(vz+h*ez)**2/2; c=2*np.pi*vt*WZ; ga=np.ones(r.shape); g0=1.
            if gf is not None and i in s.acc:
                ax,ay,ex,ey=s.acc[i]; gg=gf(r)*FA*PC; px=-gg*(s.x[i]-s.cen[:,:1]); py=-gg*(s.y[i]-s.cen[:,1:]); ga=np.exp(-((px-ax)/ex)**2/2-((py-ay)/ey)**2/2); g0=np.exp(-(ax/ex)**2/2-(ay/ey)**2/2)
            Q[:,i,0]=np.einsum('czh,cz,z,h->c',np.where((E>0)&(E<cl.Et),np.exp(-np.maximum(E,0)/cl.s2)-np.exp(-cl.W0),0),ga,c,g)
            for k in range(1,len(EB)): Q[:,i,k]=cl.f0*np.einsum('czh,cz,z,h->c',((-E>=EB[k-1])&(-E<EB[k])).astype(float),ga,c,g)
            bg[:,i]=s.bg[i]*s.lbg*g0
        return Q.astype(np.float32),n.astype(np.float32),bg.astype(np.float32)
def em(Q,n,bg,qf,w0,it=70,wmax=60.):
    """free non-negative weights of the bound bins; returns lnL per centre and weights"""
    C=Q.shape[0]; K=Q.shape[2]; w=np.repeat(w0[None,:],C,0).astype(np.float32) if w0.ndim==1 else w0.copy(); w[:,0]=1
    ac=(Q.max((0,1))>1e-12)|(n.max((0,1))>1e-9); ac[0]=True; kk=np.where(ac)[0]; Qa,na,w=Q[...,kk],n[...,kk],w[:,kk]; Qt=np.ascontiguousarray(Qa.transpose(0,2,1)); nt=np.ascontiguousarray(na.transpose(0,2,1)); Qa=np.ascontiguousarray(Qa); na=np.ascontiguousarray(na)
    def L(w):
        N=np.matmul(na,w[...,None])[...,0]; S=np.matmul(Qa,w[...,None])[...,0]/N; return N,S,(1-qf)*S+bg
    for t in range(it):
        N,S,P=L(w); a=np.matmul(Qt,((1-qf)/(P*N))[...,None])[...,0]; b=np.matmul(nt,(((1-qf)*S/P)/N)[...,None])[...,0]
        w1=w*(a/np.maximum(b,1e-30))**1.6; w1[:,0]=1; w=np.clip(w1,1e-6,wmax).astype(np.float32)
    N,S,P=L(w); W=np.zeros((C,K)); W[:,kk]=w; return np.log(P.astype(float)+1e-30).sum(1),W
def background(vring,nring):
    f=np.sort(vring[(vring>75)&(vring<300)]); rate=len(f)/nring; g=np.linspace(0,320,321)
    k=np.array([sum(np.exp(-(t-u)**2/2/15**2).sum() for u in (f,150-f,600-f)) for t in g]); k[g<75]=0; k/=np.trapezoid(k,g)
    def d(v): return rate*np.where(v<75,1/225.,np.interp(v,g,k))
    return d,rate*(1+75/225.)
