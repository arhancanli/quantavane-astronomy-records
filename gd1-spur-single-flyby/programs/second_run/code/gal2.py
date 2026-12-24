"""Frames, the two Galaxies, and the call of dl_sim.c (first program, version for RULE2)."""
import numpy as np,ctypes as ct,os
from dl_common import H,RG
KMS=1.0227121650537077e-3; K=4.740470463533349; dp=ct.POINTER(ct.c_double); P=lambda a:a.ctypes.data_as(dp); lib=ct.CDLL(H+'/code/dl_sim.dylib')
lib.model.argtypes=[dp,dp,dp,ct.c_int,ct.c_double,dp,dp]; lib.orbit.argtypes=[dp,dp,ct.c_double,ct.c_int,ct.c_int,dp]
class Frame:
    def __init__(s,r0,zsun,vsun):
        # Galactocentric axes as in astropy: x from the Sun to the centre, small tilt for the height of the Sun
        lon,lat=np.radians(266.4051),np.radians(-28.936175); c=np.array([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
        pa,pd=np.radians(192.85948),np.radians(27.12825); g=np.array([np.cos(pd)*np.cos(pa),np.cos(pd)*np.sin(pa),np.sin(pd)]); z=g-(g@c)*c; z/=np.linalg.norm(z); E=np.array([c,np.cross(z,c),z])
        t=np.arcsin(zsun/r0); T=np.array([[np.cos(t),0,np.sin(t)],[0,1,0],[-np.sin(t),0,np.cos(t)]]); s.M=T@E@RG.T; s.x0=T@np.array([-r0,0,0]); s.v0=np.array(vsun,float)
    def to_gal(s,p1,p2,d,m1,m2,vr):
        a,b=np.radians(p1),np.radians(p2); r=np.array([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]); e=np.array([-np.sin(a),np.cos(a),0.]); n=np.array([-np.sin(b)*np.cos(a),-np.sin(b)*np.sin(a),np.cos(b)]); return np.r_[s.M@(d*r)+s.x0,(s.M@(vr*r+K*d*(m1*e+m2*n))+s.v0)*KMS]
    def to_sky(s,X,V):   # X,V: (3,n) -> phi1,phi2,dist,mu1,mu2,vr
        u=s.M.T@(X-s.x0[:,None]); w=s.M.T@(V/KMS-s.v0[:,None]); d=np.sqrt((u*u).sum(0)); h=np.hypot(u[0],u[1]); vr=(u*w).sum(0)/d; return np.array([np.degrees(np.arctan2(u[1],u[0])),np.degrees(np.arcsin(u[2]/d)),d,(u[0]*w[1]-u[1]*w[0])/h/d/K,(w[2]-vr*u[2]/d)/(h/d)/d/K,vr])
def track(F,w0,pot,back=35.,fwd=45.,dt=.25):
    """unperturbed orbit today around the gap point, sorted in phi1"""
    n1,n2=int(back/dt),int(fwd/dt); a=np.empty((n1,6)); b=np.empty((n2,6)); lib.orbit(P(w0),P(pot),-dt/2,2,n1,P(a)); lib.orbit(P(w0),P(pot),dt/2,2,n2,P(b)); W=np.r_[a[::-1],b[1:]]; s=F.to_sky(W[:,:3].T,W[:,3:].T); return s[:,np.argsort(s[0])]
def galaxy(name):
    if name=='log19':   # Bonaca+2019: spherical logarithmic halo 225 km/s, Sun at 8 kpc, their printed orbit (starts at phi1=+10)
        F=Frame(8.,0.,(11.1,232.24,7.25)); pot=np.array([225*KMS,1.,0,0,3.,.28,0,1.]); o=np.load(H+'/data/log_orbit_bonaca2019.npy'); w=F.to_gal(*o); W=np.empty((1200,6)); lib.orbit(P(w),P(pot),.0125,2,1200,P(W)); s=F.to_sky(W[:,:3].T,W[:,3:].T); i=np.argmin(np.abs(s[0]+40)); return F,W[i].copy(),pot
    z=np.load(H+'/data/orbit_modern.npz'); return Frame(8.122,.0208,(12.9,245.6,7.78)),z['w0'],z['pot']
def flyby(F,w0,pot,x,n=300,half=13.):
    """x: T Gyr, bx, by pc, vx, vy km/s, logM, log rs pc, tau Myr"""
    par=np.array([x[0]*1e3,x[1]*1e-3,x[2]*1e-3,x[3]*KMS,x[4]*KMS,10**x[5],10**x[6]*1e-3,x[7]]); o=np.empty((6,n)); e=np.empty(n); r=lib.model(P(w0),P(pot),P(par),n,half,P(o),P(e)); return F.to_sky(o[:3],o[3:]),e,r
