"""Refit of the GD-1 orbit with today's Sun (8.178 kpc, 247.4 km/s) in two Galaxies: log halo (vc,q free) and disk+bulge+flattened NFW (halo strength, q free). Data: my DR4 track, Valluri+2025 distance, DESI DR2 velocities."""
from r5_data import *; from r_mod import *; from astropy.table import Table; from scipy.optimize import least_squares
D,T,k=setup(); x=np.arange(-58,-14.9,3.); f2,m1,m2=[np.polyval(t,x) for t in T]; dm=.000244*x**2+.02441*x+14.98; dist=10**(dm/5-2)
t=Table.read(L+'/data/jarvis/x/Table7_all.fits'); print(t.colnames)
c=[n for n in t.colnames if n.upper() in('VRAD','V_HELIO','VHELIO','RV','V_LOS','VLOS','V_RAD')]; print('velocity column',c)
S=Sun(8.178,(12.9,245.6,7.78),.0208)
# heliocentric velocity from VGSR with the Sun used by the table's authors: take VGSR and the same solar vector projected
p1=np.array(t['phi1'],float); p2=np.array(t['phi2'],float); vg=np.array(t['VGSR'],float); ev=np.array(t['V_ERR'],float); pt=np.array(t['P_THIN'],float); s=(pt>.8)&(ev<6)&(p1>-60)&(p1<-13); co=np.polyfit(p1[s],vg[s],4)
for _ in range(5): r=vg[s]-np.polyval(co,p1[s]); g=np.abs(r)<9; co=np.polyfit(p1[s][g],vg[s][g],4)
VG=np.polyval(co,x); print('VGSR at -33: %.1f'%np.polyval(co,-33))
def obs(w,pot,back=70.,fwd=20.):
    dt=.25; n=int(back/dt); o=np.empty((n,6)); 
    lib.orbit(P(w),P(pot),dt,n,P(o)); W=o; g=fromg(S,W); return g,W
def vgsr(g):
    a,b=np.radians(g[0]),np.radians(g[1]); r=np.array([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]); return g[5]+(S.M@r).T@S.v0
def pots(kind,q): 
    if kind=='modlog': return np.array([0,q[0]*KMS,q[1],0,0,0,0,0,0,0.])
    return np.array([1,6.8e10,3.,.28,5e9,1.,(q[0]*KMS)**2,15.6,q[1],0.])
def vc0(p):
    o=np.empty((2,6)); lib.orbit(P(np.array([8.178,0,0,0,1e-9,0])),P(p),1e-3,2,P(o)); return np.sqrt(8.178*abs(o[1,3]/1e-3))/KMS
def res(z,kind,full=False):
    w=tog(S,-8.,*z[:5]); g,W=obs(w,pots(kind,z[5:7])); o=np.argsort(g[0]); i=lambda c: np.interp(x,g[0][o],c[o]); u=vgsr(g)
    if full: return i(g[1])-f2,i(g[2])/dist-1,i(g[3])-m1,i(g[4])-m2,i(u)-VG,g,W
    return np.r_[(i(g[1])-f2)/.05,(i(g[2])/dist-1)/.10,(i(g[3])-m1)/.04,(i(g[4])-m2)/.03,(i(u)-VG)/1.5,(vc0(pots(kind,z[5:7]))-229)/(3. if kind=='modmw' else 15.)]
for kind,st in(('modlog',[220,.9]),('modmw',[385,.9])):
    best=None
    for d0 in(8.6,9.2):
        r=least_squares(res,[np.polyval(T[0],-15)-.2,d0,-9.8,-2.4,-190.,*st],args=(kind,),x_scale=[.1,.2,.2,.1,5,10,.05],bounds=([-6,6,-16,-6,-400,100,.6],[4,12,-5,0,100,700,1.4])); best=r if best is None or r.cost<best.cost else best
    z=best.x; a=res(z,kind,True); print(kind,'chi2/n %.1f/%d'%(2*best.cost,5*len(x)),'phi2,d,mu1,mu2,vr at -8:',z[:5].round(3),'halo',z[5:].round(3),'rms phi2 %.3f d %.3f mu1 %.3f mu2 %.3f vr %.2f'%tuple(np.std(q) for q in a[:5]))
    pot=pots(kind,z[5:7]); pass
    # end point as in the published set-up: go 6.5 Myr against the motion so that the first star ends near phi1=+10
    w=tog(S,-8.,*z[:5]); w2=w.copy(); w2[3:]*=-1; o=np.empty((400,6)); lib.orbit(P(w2),P(pot),.05,400,P(o)); o[:,3:]*=-1; g=fromg(S,o); j=np.argmin(np.abs(g[0]-10)); orb=np.array([c[j] for c in g]); print('  vc at the Sun %.1f'%vc0(pot),' end point',orb.round(3)); g,W=obs(tog(S,*orb),pot); print('  time from end point to phi1=-40: %.2f Myr'%(.25*np.argmin(np.abs(g[0]+40))),' model at -33: d %.2f mu1 %.2f mu2 %.2f'%tuple(np.interp(33,-g[0],c) for c in g[2:5]))
    np.savez(C+'/orbit_%s.npz'%kind,r0=8.178,v=np.array([12.9,245.6,7.78]),z=.0208,orb=orb,pot=pot)
