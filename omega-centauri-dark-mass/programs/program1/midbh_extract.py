import numpy as np,os
from astropy.io import fits
b=os.path.expanduser('WORK/')
f=fits.open(b+'data/catsel.fits',memmap=True)[1]; d=f.data; n=len(d); print('rows',n)
RA0,DE0=201.696833,-47.479569
ra=np.array(d['RA']); de=np.array(d['DEC']); x=(ra-RA0)*np.cos(np.radians(DE0))*3600; y=(de-DE0)*3600; k=np.where(np.hypot(x,y)<105)[0]
o={'ID':np.array(d['ID'])[k],'x':x[k],'y':y[k]}
for c in ['pmra_corrected','pmdec_corrected','pmra_corrected_err','pmdec_corrected_err','vlos','vlos_err','f625w','f814w','selection_hq_astrometry','selection_hq_astrometry_and_membership','selection_hq_los']: o[c]=np.array(d[c])[k]
np.savez_compressed(b+'data/core105.npz',**o); r=np.hypot(o['x'],o['y'])
e=np.hypot(o['pmra_corrected']*o['pmra_corrected_err'],o['pmdec_corrected']*o['pmdec_corrected_err'])/np.hypot(o['pmra_corrected'],o['pmdec_corrected'])
P1=(e<.194)&np.isfinite(o['f625w'])&np.isfinite(o['f814w']); P2=o['selection_hq_astrometry']==1
print('kept',len(k)); 
for a,b_ in [(0,3),(3,10),(10,30),(30,100)]:
    m=(r>=a)&(r<b_); print('R %d-%d all %d  P1 %d  P2 %d'%(a,b_,m.sum(),(m&P1).sum(),(m&P2).sum()))
v=np.hypot(o['pmra_corrected'],o['pmdec_corrected'])*4.74047*5.43; m=(r>30)&(r<100); ar=np.pi*(1e4-900)
for nm,P in (('P1',P1),('P2',P2)): print(nm,'ring 30-100: v>62 %d, >75 %d, >75 per arcsec2 %.5f; quantiles of v>75:'%((m&P&(v>62)).sum(),(m&P&(v>75)).sum(),(m&P&(v>75)).sum()/ar),np.percentile(v[m&P&(v>75)],[5,25,50,75,95]).round(0))
for nm,i,xx,yy in [('A',532867,-.260,-.051),('C',1422379,-.476,.728),('D',476492,.003,.886),('E',509644,1.155,-.666),('F',476467,2.139,1.105)]:
    j=np.where(o['ID']==i)[0]; print(nm,j, (np.round(o['x'][j],3),np.round(o['y'][j],3)),'paper',xx,yy,'P1',P1[j],'P2',P2[j])
