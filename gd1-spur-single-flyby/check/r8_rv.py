"""Velocities of the spur against the stream: DESI DR2 table of Jarvis+2026; membership without motions: place, colour done by the table; velocity window +-25 km/s, metallicity below -1.8."""
from r5_data import *; from astropy.table import Table
t=Table.read(L+'/data/jarvis/x/Table7_all.fits'); g=lambda n: np.array(t[n],float); p1,p2,V,E,F,dV=map(g,('phi1','phi2','VGSR','V_ERR','FEH','DELTA_VGSR')); pt=g('P_THIN'); pc=g('P_COCOON'); print('rows',len(t),'P_THIN range',np.nanmin(pt),np.nanmax(pt),'P sum <0.5:',((pt+pc)<.5).sum())
T=np.load(L+'/data/track_dr3.npz'); D,Tr,k=setup(); d=p2-np.polyval(Tr[0],p1); s=(np.abs(d)<.3)&(pt>.5)&(p1>-60)&(p1<-12); co=np.polyfit(p1[s],V[s],4)
for _ in range(6): r=V-np.polyval(co,p1); u=s&(np.abs(r)<3*np.hypot(E,2.5)); co=np.polyfit(p1[u],V[u],4,w=1/np.hypot(E[u],2.5))
r=V-np.polyval(co,p1); q=(p1>-36)&(p1<-26.5)&(d>.62)&(d<1.85); print('all table stars in the clean spur box',q.sum()); 
for i in np.where(q)[0]: print('  %.1f %.2f dV %+.1f +- %.1f FeH %.2f Pthin %.2f Pcoc %.2f dmu1 %+.2f dmu2 %+.2f'%(p1[i],d[i],r[i],E[i],F[i],pt[i],pc[i],float(t['DELTA_PM_PHI1'][i]),float(t['DELTA_PM_PHI2'][i])))
m=q&(np.abs(r)<10); w=1/(E[m]**2+2.5**2); print('|dV|<10: n',m.sum(),'mean %+.2f +- %.2f'%((r[m]*w).sum()/w.sum(),w.sum()**-.5)); c=u&(p1>-36)&(p1<-26.5); print('main stream there n',c.sum(),'mean %+.2f'%np.average(r[c],weights=1/(E[c]**2+6)))
