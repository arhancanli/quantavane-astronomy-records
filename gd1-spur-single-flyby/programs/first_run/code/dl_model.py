"""Our own re-writing (numpy) of the printed encounter model of Bonaca+2019 (github abonaca/gd1_spur, MIT): spherical log halo 225 km/s, thin line of stars on the GD-1 orbit,
Hernquist lump. Units kpc, Myr, Msun. Output in the GD-1 frame, offsets loop minus stream at equal phi1, as in their Fig. 4."""
import numpy as np, os
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
G=4.498502e-12; KMS=1.0227121650537077e-3; VC=225*KMS; K=4.740470463533349
RG=np.array([[-0.4776303088,-0.1738432154,0.8611897727],[0.510844589,-0.8524449229,0.111245042],[0.7147776536,0.4930681392,0.4959603976]])
def galmat(): # ICRS -> Galactocentric axes (x to the centre), z_sun=0, as in astropy
    from astropy.coordinates import SkyCoord; import astropy.units as u
    g=SkyCoord(l=[0,90,0]*u.deg,b=[0,0,90]*u.deg,frame='galactic').icrs.cartesian.xyz.value.T
    c=SkyCoord(266.4051*u.deg,-28.936175*u.deg).cartesian.xyz.value; z=g[2]-(g[2]@c)*c; z/=np.linalg.norm(z); return np.array([c,np.cross(z,c),z])
M=galmat()@RG.T   # GD-1 frame -> Galactocentric axes
def set_sun(r0=8.,v=(11.1,232.24,7.25)):
    global X0,V0; X0=np.array([-r0,0,0]); V0=np.array(v)
set_sun()
def basis(p1,p2):
    c1,s1,c2,s2=np.cos(p1),np.sin(p1),np.cos(p2),np.sin(p2)
    return np.array([c2*c1,c2*s1,s2]),np.array([-s1,c1,0*c1]),np.array([-s2*c1,-s2*s1,c2])
def to_gal(p1,p2,d,m1,m2,vr):
    r,a,b=basis(np.radians(p1),np.radians(p2)); x=M@(d*r)+X0; v=M@(vr*r+K*d*m1*a+K*d*m2*b)+V0; return x,v*KMS
def to_gd1(x,v):
    u=(x-X0)@M; w=(v/KMS-V0)@M; d=np.sqrt((u**2).sum(1)); p1=np.arctan2(u[:,1],u[:,0]); p2=np.arcsin(u[:,2]/d); r,a,b=basis(p1,p2)
    return np.degrees(p1),np.degrees(p2),d,(w.T*a).sum(0)/K/d,(w.T*b).sum(0)/K/d,(w.T*r).sum(0)
def acc(x): return -VC**2*x/(x*x).sum(-1,keepdims=True)
def leap(x,v,dt,n):
    v=v+.5*dt*acc(x)
    for _ in range(n-1): x=x+dt*v; v=v+dt*acc(x)
    x=x+dt*v; return x,v+.5*dt*acc(x)
ORB=np.load(H+'/data/log_orbit_bonaca2019.npy')
def stream0(T,Tstream=56.,N=1000):
    x,v=to_gal(*ORB); x,v=leap(x[None],v[None],-.25,int(round(T/.25))); dt=Tstream/N; X=[];V=[]
    for _ in range(N): X.append(x[0]);V.append(v[0]); x,v=leap(x,v,dt,1)
    return np.array(X),np.array(V)
def encounter(T,b,phi,vn,theta,m,rs,Tgap=29.176,Tstream=56.,N=1000,Tenc=10.,dtf=.05,dtc=.25):
    """phi, theta in degrees as in model_examples; perturber speed vn is in the Galactic rest frame, perpendicular to the stream."""
    X,V=stream0(T,Tstream,N); i=int(Tgap/(Tstream/N)); xg,vg=X[i],V[i]
    bi=np.array([vg[2],0,-vg[0]]); bj=np.cross(vg,bi); bi/=np.linalg.norm(bi); bj/=np.linalg.norm(bj)
    ph,th=np.radians(phi),np.radians(theta); B=b*1e-3*(np.cos(ph)*bi+np.sin(ph)*bj); vi=np.cross(vg,B); vj=np.cross(B,vi); vi/=np.linalg.norm(vi); vj/=np.linalg.norm(vj)
    xs,vs=(xg+B)[None],(vn*KMS*(np.cos(th)*vi+np.sin(th)*vj))[None]; n=int(round(Tenc/dtf))
    xs,vs=leap(xs,vs,-dtf,n); X,V=leap(X,V,-dtf,n); a=rs*1e-3; E0=.5*(V**2).sum(1)+VC**2*np.log(np.sqrt((X**2).sum(1)))
    def A(x,p):
        d=x-p; r=np.sqrt((d*d).sum(1,keepdims=True)); return acc(x)-G*m*d/(r*(r+a)**2)
    V=V+.5*dtf*A(X,xs)
    vs=vs+.5*dtf*acc(xs)
    for k in range(2*n):
        X=X+dtf*V; xs=xs+dtf*vs; V=V+dtf*A(X,xs); vs=vs+dtf*acc(xs)
    V=V-.5*dtf*A(X,xs); dE=.5*(V**2).sum(1)+VC**2*np.log(np.sqrt((X**2).sum(1)))-E0
    nn=int(round((T-Tenc)/dtc)); X,V=leap(X,V,(T-Tenc)/nn,nn); return to_gd1(X,V),dE
def offsets(g,dE,p1=97,p2=92):
    # loop = from the first star of the trailing half above its 97th percentile of |energy change| to the last star of the other half above its 92nd (their cut, sign-free)
    n=len(dE); h=n//2; e=np.abs(dE); i1=np.where(e[:h]>np.percentile(e[:h],p1))[0]; i2=np.where(e[h:]>np.percentile(e[h:],p2))[0]
    lo=np.zeros(n,bool); lo[i1[0]:i2[-1]+h]=True; s=np.argsort(g[0][~lo]); out=[c-np.interp(g[0],g[0][~lo][s],c[~lo][s]) for c in g[1:]]; return lo,out  # dphi2, ddist, dmu1, dmu2, dvr
