"""Transit of a planet with a ring, own model (quadrature in the planet frame, compiled sum)."""
import numpy as np,ctypes,os
from numpy.ctypeslib import ndpointer as P
L=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'rings_lc.so')); d=P(np.float64,flags='C'); f=P(np.float32,flags='C')
L.rings_lc.argtypes=[ctypes.c_int,d,d,ctypes.c_double,ctypes.c_int,f,f,f,f,ctypes.c_double,ctypes.c_double,d]; L.rings_lc.restype=None
SATURN=((1.24,1.53,.10),(1.53,1.95,1.5),(1.95,2.03,.10),(2.03,2.27,.50))   # C, B, Cassini division, A: radii in planet radii, normal optical depth
def opaque(ro,ri=1.24): return ((ri,ro,99.),)
def disc(nr=14):
    X=[];Y=[];W=[];H=[]
    for i in range(nr):
        r0,r1=i/nr,(i+1)/nr; n=max(6,int(round(2*np.pi*(i+.5)))); r=np.sqrt((r0*r0+r1*r1)/2); th=2*np.pi*(np.arange(n)+.5*(i%2))/n; A=np.pi*(r1*r1-r0*r0)/n
        X+=list(r*np.cos(th));Y+=list(r*np.sin(th));W+=[A]*n;H+=[np.sqrt(A)]*n
    return [np.array(v) for v in (X,Y,W,H)]
D0=disc()
def ring(zones,q,delta,dr=.075):
    """q=|sin B| axis ratio, delta position angle of the long axis to the path (rad)"""
    q=max(q,1e-3); X=[];Y=[];W=[];H=[]
    for ri,ro,tau in zones:
        op=1-np.exp(-tau/q); nr=max(1,int(np.ceil((ro-ri)/dr))); e=np.linspace(ri,ro,nr+1)
        for i in range(nr):
            r=np.sqrt((e[i]**2+e[i+1]**2)/2); n=int(round(2*np.pi*r/dr/1.1)); th=2*np.pi*(np.arange(n)+.5*(i%2))/n; a=q*np.pi*(e[i+1]**2-e[i]**2)/n; x=r*np.cos(th); y=q*r*np.sin(th); hh=np.sqrt(a); out=np.clip(.5+(np.hypot(x,y)-1)/hh,0,1); g=out>0
            X+=list(x[g]);Y+=list(y[g]);W+=list((a*op*out)[g]);H+=[hh]*int(g.sum())
    X,Y=np.array(X),np.array(Y); c,s=np.cos(delta),np.sin(delta); return [X*c-Y*s,X*s+Y*c,np.array(W),np.array(H)]
def nodes(zones=None,q=0,delta=0):
    if zones is None or q<=0: N=D0
    else: R=ring(zones,q,delta); N=[np.concatenate(v) for v in zip(D0,R)]
    return [np.ascontiguousarray(v,np.float32) for v in N]
PL=nodes()
def area(N): return float(N[2].sum()/np.pi)      # blocked area in units of the planet's disc
def raw(x,y,k,u1,u2,N=PL):
    o=np.empty(len(x)); L.rings_lc(len(x),np.ascontiguousarray(x,float),np.ascontiguousarray(y,float),k,len(N[0]),*N,u1,u2,o); return o
G=6.6743e-8
def ar(lnrho,Pd): return (G*np.exp(lnrho)*(Pd*86400)**2/(3*np.pi))**(1/3)
def path(t,Pd,b,lnrho): 
    a=ar(lnrho,Pd); ph=2*np.pi*t/Pd; return a*np.sin(ph),abs(b)*np.cos(ph)
