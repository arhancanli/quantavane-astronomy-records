"""First program, checks made after the main number was known (not in the rule)."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from first_lib import *; from first_run import *
def one(tag,t,extra=None,W=W200,noise_=None):
    o,d=noise(t) if noise_ is None else noise_; T=Test(t,o,extra=extra,W=W); q=T(d); print('%-52s n %4d lnB %5.2f along %4.0f +- %3.0f %s'%(tag,len(t),q['lnB'],q['par'],T.se,q['verdict'])); return T,q,o,d
def magdip(tag,t):
    """dipole of constant magnitude along the printed axis, no flow, structure of the standard model as noise"""
    o,d=noise(t); n,z,r,F=geom(t); X,_=design(t); C=(F[:,None]*F[None])*Cvv(n,r)+np.diag(o+(F*SS)**2); c,V,_,_=gls(d,np.hstack([X,(n@E0)[:,None]]),C); c0,V0,_,_=gls(d,np.hstack([X,(n@E0)[:,None]]),np.diag(o+(F*SD)**2))
    print('%-40s n %4d magnitude per unit cosine along the axis %.3f +- %.3f (with flows of an ordinary universe), +- %.3f noise only: %.3f; mean F of the sample 1e-4 mag per km/s: %.2f'%(tag,len(t),c[-1],np.sqrt(V[-1,-1]),np.sqrt(V0[-1,-1]),c0[-1],1e4*F.mean())); return c0[-1],np.sqrt(V0[-1,-1]),F.mean()
A=pick(); n=unit(A.l.values,A.b.values); isz=(A.survey=='ZTF').values.astype(float)
T,q,o,d=one('main again',A)
am=isz*(1/np.cos(np.radians(A.dec.values-33.36))-1); one('E2 plus free terms: dust, ZTF height above horizon',A,np.stack([A.ebv.values,am],1))
mw=np.stack([(A.survey==s).values*(A.b.values>0) for s in ('ZTF','HSF','CSP2')],1).astype(float); one('E2b own zero point per survey and galactic half',A,mw)
ms=np.stack([(A.survey==s).values*(A.dec.values>x) for s,x in (('ZTF',20),('HSF',0),('CSP2',0))],1).astype(float); one('E2c own zero point per survey and declination half',A,ms)
B=pick(src=('z_gal','z_snid','z_nonSEDm','z_SEDm')); ex=[]
for s in (('z_snid',),('z_nonSEDm','z_SEDm')): m=B.src.isin(s).values.astype(float); ex+=[m,m*(B.zcmb.values-.04)/.02]
one('E3 all redshifts, own zero point and slope each',B,np.stack(ex,1)); C=B[B.src.isin(['z_snid','z_nonSEDm','z_SEDm'])].reset_index(drop=True); one('E3b only those without a host redshift',C)
n0,z0,r0,F0=geom(A); X,_=design(A); w=1/(o+(F0*SD)**2); G=np.hstack([X,-F0[:,None]*n0]); V=np.linalg.inv(G.T@(G*w[:,None])); e=(d-G@(V@(G.T@(w*d))))*np.sqrt(w)
for c in (3.,2.5): k=np.abs(e)<c; one('E6 without outliers beyond %.1f sigma (%d)'%(c,(~k).sum()),A[k].reset_index(drop=True))
print(); a1=magdip('near, 0.015-0.0678, all',A); a2=magdip('near, ZTF',pick(('ZTF',))); a3=magdip('far, 0.0678-0.10, all',pick(z0=.0678,z1=.10)); a4=magdip('far, 0.0678-0.13, all',pick(z0=.0678,z1=.13)); a5=magdip('far, 0.0678-0.13, ZTF',pick(('ZTF',),z0=.0678,z1=.13))
for t,x,y in (('all',a1,a4),('ZTF',a2,a5)): print(t,'E1 if a calibration error made the near signal, far should be %.3f; found %.3f +- %.3f: %.1f sigma apart; a flow of 419 that goes on would give %.3f'%(x[0],y[0],y[1],(y[0]-x[0])/np.hypot(x[1],y[1]),-419*y[2]))
# E5 the same supernovae in ZTF and HSF
H=ALL[(ALL.survey=='HSF')&ALL.inZTF.astype(bool)].copy(); Z=ALL[(ALL.survey=='ZTF')&ALL.good].set_index('name'); H=H[H.name.isin(Z.index)]; Zq=Z.loc[H.name]; mz=Zq.mB.values+.157*Zq.x1.values-2.576*Zq.c.values; y=mz-H.mB.values; nn=unit(H.l.values,H.b.values); k=np.abs(y-np.median(y))<.5; c=(nn@E0)[k]; G=np.stack([np.ones(k.sum()),c],1); cf,res,_,_=np.linalg.lstsq(G,y[k],rcond=None); s=np.std(y[k]-G@cf); print('E5 same supernovae, ZTF minus Hawaii distance: n %d scatter %.3f, gradient along the axis %.3f +- %.3f mag per unit cosine (near signal in ZTF %.3f)'%(k.sum(),s,cf[1],s*np.sqrt(np.linalg.inv(G.T@G)[1,1]),a2[0]))
