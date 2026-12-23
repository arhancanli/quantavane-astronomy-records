# one amplitude and one phase for both detectors, as in the published analysis of GW150914; and areas before with randomly directed spins
from cal import *; from before import bank_at,XG
def tie(p,d,q=.85):
    # complex amplitude ratio L1/H1 of the relativity fit (whole signal)
    lA,ph=bank_at(q,0.); o=[]
    for k,x in enumerate(d):
        t,y=x.cut(p['tp'][k]-.3,p['tp'][k]+.05); L=x.Li(len(t)); u=(t-p['tp'][k])/(p['M']*MS); h=np.exp(np.interp(u,XG,lA,right=-30)-1j*np.interp(u,XG,ph)); X=L@h.real; Z=L@h.imag; c=np.linalg.lstsq(np.c_[X,Z],L@y,rcond=None)[0]; o.append(c[0]-1j*c[1])     # signal = Re[(c0 - i c1) h]
    return o[1]/o[0]
def tied(r,z,y=None):
    y=r.y if y is None else y; XX=ZZ=XZ=u=v=0
    for i,(X,Z) in enumerate(r.T):
        X=X.astype(float); Z=Z.astype(float); g=1. if i==0 else z; a=g.real*X-g.imag*Z; b=-(g.real*Z+g.imag*X); XX=XX+(a*a).sum(0); ZZ=ZZ+(b*b).sum(0); XZ=XZ+(a*b).sum(0); u=u+y[i]@a; v=v+y[i]@b
    D_=np.maximum(XX*ZZ-XZ**2,1e-30); r2=(ZZ*u*u-2*XZ*u*v+XX*v*v)/D_; return r2,.5*np.log(D_)
def tiedlike(r,z,y=None): r2,ld=tied(r,z,y); return np.where(r.vis,lnB(r2,ld,'amp1'),-50).reshape(len(LAW),len(SP))+jac(r)
def spinpool(rng): pool=rng.random((400000,2)); x=(pool*rng.uniform(-1,1,(400000,2))).mean(1); o=np.argsort(x); return x[o],pool[o]
def areas(z,P,rng):
    """chain of the first program (chirp mass, mass ratio, aligned spin) -> ln area before: smallest spins, spins with random directions"""
    M=z[:,0]*(1+z[:,1])**1.2/z[:,1]**.6; m1=M/(1+z[:,1]); m2=M-m1; x,pool=P; a=pool[np.clip(np.searchsorted(x,z[:,2])+rng.integers(-300,300,len(z)),0,len(x)-1)]; return np.log((m1**2+m2**2)*(1+s1(z[:,2]))/2),np.log((m1**2*(1+s1(a[:,0]))+m2**2*(1+s1(a[:,1])))/2)
