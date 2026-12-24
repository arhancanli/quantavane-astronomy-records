"""Shared pieces: orbit, dip of a dark disc in front of a limb darkened star, mass from the velocity size. Only numpy."""
import csv,os,sys,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); TAB=os.path.join(os.path.dirname(HERE),'tables')
MSUN_MJ=1047.35; RSUN_RJ=9.731            # solar mass and radius in units of Jupiter (equatorial radius 71492 km)
P0,T00=5.969405,2890.4544                 # reference clock, days, BTJD = BJD_TDB - 2457000
# ---- star, from the Gaia DR4 table of star parameters (FLAME), errors widened to 7 and 5 percent
MS,SMS,RS,SRS=1.148,0.080,1.283,0.064
def table(name):
    with open(os.path.join(TAB,name)) as f: return list(csv.DictReader(f))
def kepler(M,e):
    M=np.mod(M+np.pi,2*np.pi)-np.pi; E=M+e*np.sin(M)/(1-np.sin(M+e)+np.sin(M)) if e>0 else M+0.
    for _ in range(9): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
def true_anomaly(t,P,T0,e,w):
    """T0 = moment when the companion stands in front of the star; w = argument of periastron of the star's orbit"""
    f0=np.pi/2-w; E0=2*np.arctan2(np.sqrt(1-e)*np.sin(f0/2),np.sqrt(1+e)*np.cos(f0/2)); return kepler(2*np.pi*(t-T0)/P+E0-e*np.sin(E0),e)
def velocity(t,P,T0,e,w): f=true_anomaly(t,P,T0,e,w); return np.cos(f+w)+e*np.cos(w)
_r=(np.arange(300)+.5)/300; _r=np.sin(_r*np.pi/2); _d=np.gradient(_r); _mu=np.sqrt(1-_r*_r)
def lost(z,k,u1,u2):
    """share of the light covered by a dark disc of radius k at distance z (star radius 1)"""
    W=(1-u1*(1-_mu)-u2*(1-_mu)**2)*2*_r*_d; W=W/W.sum(); z=np.maximum(np.atleast_1d(z)[:,None],1e-9); c=(z*z+_r*_r-k*k)/(2*z*_r)
    return (np.where(z<k-_r,1.,np.arccos(np.clip(c,-1,1))/np.pi)*W).sum(1)
_g=np.linspace(-1,1,5)*.4
def dip(t,ex,P,T0,e,w,aR,b,k,u1,u2):
    """light lost at the times t (each an exposure of length ex), all near a dip"""
    tt=t[:,None]+_g[None,:]*ex[:,None]; f=true_anomaly(tt,P,T0,e,w); d=aR*(1-e*e)/(1+e*np.cos(f)); ci=b*(1+e*np.sin(w))/(aR*(1-e*e)); s=np.sin(f+w); z=d*np.sqrt(np.maximum(1-s*s*(1-ci*ci),0)); front=s>0
    zz=np.linspace(0,1+k+.02,160); L=lost(zz,k,u1,u2); return np.where(front,np.interp(z,zz,L,right=0.),0.).mean(1)
def a_over_r(P,M,R): return 4.2083*(P*P*M)**(1/3)/R    # P in days, M and R solar
def mass(K,P,M,sini,e):
    """companion mass in Jupiter masses from the size K (km/s) of the star's velocity change"""
    f=1.0361e-7*(1-e*e)**1.5*np.abs(K)**3*P; m=np.full(np.broadcast(f,M,sini).shape,.05)
    for _ in range(60): m=(f*(M+m)**2)**(1/3)/sini
    return m*MSUN_MJ
def windows(half=.40):
    """points around every dip; returns time, flux, exposure, group number"""
    R=table('light_curve.csv'); t=np.array([float(r['time_btjd']) for r in R]); y=np.array([float(r['flux']) for r in R]); s=np.array([int(r['sector']) for r in R]); n=np.round((t-T00)/P0).astype(int); h=t-T00-n*P0; k=abs(h)<half; ex=np.where(s==2,30.,10.)/1440
    keep=np.zeros(len(t),bool); info=[]
    for j in np.unique(n[k]):
        i=k&(n==j)
        if (abs(h[i])<.055).sum()<(4 if s[i][0]==2 else 12) or (h[i]<-.08).sum()<5 or (h[i]>.08).sum()<5: continue
        keep|=i; info.append((int(j),int(s[i][0]),int(i.sum())))
    return t[keep],y[keep],ex[keep],n[keep],s[keep],info
def velocities():
    R=[r for r in table('gaia_velocities.csv') if r['valid']=='True']; return [np.array([float(r[c]) for r in R]) for c in('time_bjd_minus_2457000','velocity_km_s','error_km_s','signal_to_noise')]
