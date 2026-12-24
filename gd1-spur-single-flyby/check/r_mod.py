import numpy as np, ctypes as ct; from r_common import *
import warnings; warnings.filterwarnings('ignore')
lib=ct.CDLL(C+'/r_sim.dylib'); dp=ct.POINTER(ct.c_double); P=lambda a:a.ctypes.data_as(dp); KMS=1.0227121650537077e-3; K=4.740470463533349
lib.model.argtypes=[dp,dp,dp,ct.c_int]+[ct.c_double]*4+[dp]*3; lib.orbit.argtypes=[dp,dp,ct.c_double,ct.c_int,dp]
class Sun:
    def __init__(s,r0=8.,v=(11.1,232.24,7.25),z=0.):
        import astropy.coordinates as co, astropy.units as u
        f=co.Galactocentric(galcen_coord=co.ICRS(ra=266.4051*u.deg,dec=-28.936175*u.deg),galcen_distance=r0*u.kpc,z_sun=z*u.kpc,galcen_v_sun=co.CartesianDifferential(*[x*u.km/u.s for x in v]))
        def g(x): c=co.SkyCoord(co.ICRS(co.CartesianRepresentation(*(np.array(x,float)*u.kpc)))).transform_to(f); return np.array([c.x.to_value(u.kpc),c.y.to_value(u.kpc),c.z.to_value(u.kpc)])
        s.x0=g([1e-9,0,0]); s.M=np.array([g(e)-s.x0 for e in np.eye(3)]).T@R.T; s.v0=np.array(v)   # GD-1 axes -> Galactocentric
def tog(S,p1,p2,d,m1,m2,vr):
    a,b=np.radians(p1),np.radians(p2); r=np.array([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]); e=np.array([-np.sin(a),np.cos(a),0]); n=np.array([-np.sin(b)*np.cos(a),-np.sin(b)*np.sin(a),np.cos(b)]); return np.r_[S.M@(d*r)+S.x0,(S.M@(vr*r+K*d*(m1*e+m2*n))+S.v0)*KMS]
def fromg(S,W):
    u=(W[:,:3]-S.x0)@S.M; v=(W[:,3:]/KMS-S.v0)@S.M; d=np.sqrt((u*u).sum(1)); rho=np.hypot(u[:,0],u[:,1]); p1=np.degrees(np.arctan2(u[:,1],u[:,0])); p2=np.degrees(np.arcsin(u[:,2]/d)); vr=(u*v).sum(1)/d; m1=(u[:,0]*v[:,1]-u[:,1]*v[:,0])/rho/d/K; m2=(v[:,2]-vr*u[:,2]/d)/(rho/d)/d/K; return p1,p2,d,m1,m2,vr
ORB19=np.array([10.,-2.5127,10.94,-7.261,-1.5559,-302.2534]); ORB19=np.load(C+'/pub/log_orbit.npy')
LOG=np.array([0,225*KMS,1.,0,0,0,0,0,0,0.])
def run(S,w,pot,x,n=2000,Ts=56.,Tenc=10.,dtf=.05,dtc=.5):
    """x: T Gyr, bx, by pc, vx, vy km/s, logM, rs pc, Tgap Myr"""
    par=np.array([x[0]*1e3,x[1]*1e-3,x[2]*1e-3,x[3]*KMS,x[4]*KMS,10**x[5],x[6]*1e-3,x[7]]); o=np.empty((n,6)); e=np.empty(n); s=np.empty(6); r=lib.model(P(w),P(pot),P(par),n,Ts,Tenc,dtf,dtc,P(o),P(e),P(s)); assert r==0; return fromg(S,o),e,s
