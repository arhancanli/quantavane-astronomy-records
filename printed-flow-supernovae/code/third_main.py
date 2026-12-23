"""Third program: main number, single surveys, all redshift sources, the galaxy map"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from third_lib import *; from third_lib import _pp,_pl,_r
print('one-point radial rms',np.sqrt(_pp[0]).round(0),'sphere 200, 150: 3D rms',np.sqrt(3*varU(200)).round(0),np.sqrt(3*varU(150)).round(0),'| flow at centre made by matter beyond 200,150,125,50: per axis',[round(float(np.sqrt(cov_ext(np.array([[1.,0,0]]),np.array([0.]),R)[0,0]))) for R in (200.,150.,125.,50.)])
e=SkyCoord(l=298*u.deg,b=-8*u.deg,frame='galactic').icrs; print('printed direction RA, Dec',round(e.ra.deg),round(e.dec.deg),'Vext along printed',round(float(VEXT@AX)),'|Vext|',round(float(np.linalg.norm(VEXT))))
t=samples(); t.to_pickle(B+'work/sample.pkl'); A=main(t); print('N',A.sv.value_counts().to_dict(),len(A),'hsf by PGC in CF4 still inside',int(A.cf4pgc.sum()))
G=grid(); np.save(B+'work/grid.npy',G)
def show(tag,t,**k):
    s=Sky(t,**k); U,E,O=s.sphere(); a=float(np.sqrt(AX@E@AX)); q0,V0=s.vec((s.n@AX)[:,None],0*s.L); print('%-34s n %4d lnB %5.2f | sphere along %4.0f +- %3.0f | vector %s +- %s | simple along %4.0f +- %3.0f (random only)| sig %s'%(tag,len(t),s.lnB(),U@AX,a,U.round(0),np.sqrt(np.diag(E)).round(0),q0[0],np.sqrt(V0[0,0]),{k:round(v,3) for k,v in s.sig.items()}),flush=True); return s
s=show('MAIN',A)
for v in ('ZTF','HSF','CSP'): show('only '+v,main(t,sv=(v,),dedup=False))
show('without ZTF',main(t,sv=('HSF','CSP')))
C=main(t,src=('z_gal','hsf','csp','z_snid','z_nonSEDm','z_SEDm')); g=C.sv.where(C.src.isin(['z_gal','hsf','csp']),C.src.where(C.src=='z_snid','z_oth')); show('all sources, as in the first program',C); show('all sources, own zero+scatter',C,grp=g); H=C[C.src.isin(['z_snid','z_nonSEDm','z_SEDm'])].reset_index(drop=True); print(H.src.value_counts().to_dict()); show('only without host redshift',H,grp=H.src.where(H.src=='z_snid','z_oth'))
# the ordinary flow of this very sample
w=s.sphere(); W=s.w; print('ordinary model alone (no noise), same weights: rms along printed %.0f'%np.sqrt(AX@(W.T@(s.FF*s.L)@W)@AX),'noise alone %.0f'%np.sqrt(AX@(W.T@s.cN()@W)@AX))
q,V=s.vec((s.n@AX)[:,None],0*s.L); 
tot,inn,bad=mapv(s,G); m1=lambda v:(W.T@(-s.F*v))@AX
print('map: outside grid',bad,'| same estimator applied to the map: total %.0f, inside part %.0f, external part %.0f'%(m1(tot),m1(inn),m1(tot-inn)),'vector total',(W.T@(-s.F*tot)).round(0))
g1,_=s.vec((s.n@AX)[:,None],0*s.L,y=-s.F*tot); g2,_=s.vec((s.n@AX)[:,None],0*s.L,y=-s.F*inn); print('simple estimator (weights of the sample) on the map: total %.0f, inside %.0f; on the data %.0f +- %.0f'%(g1[0],g2[0],q[0],np.sqrt(V[0,0])))
b,V=s.vec(np.stack([tot],1),0*s.L); print('data regressed on the map (1 = map right, zero = no): %.2f +- %.2f'%(b[0],np.sqrt(V[0,0]))); b,V=s.vec(np.stack([inn,s.n@AX],1),0*s.L); print('data on inside map and uniform flow along printed: beta/0.43 = %.2f +- %.2f, uniform %.0f +- %.0f'%(b[0],np.sqrt(V[0,0]),b[1],np.sqrt(V[1,1])))
b,V=s.vec(np.hstack([inn[:,None],s.n]),0*s.L); print('... free vector: inside %.2f +- %.2f, vector'%(b[0],np.sqrt(V[0,0])),b[1:].round(0),'+-',np.sqrt(np.diag(V))[1:].round(0),'along %.0f +- %.0f'%(b[1:]@AX,np.sqrt(AX@V[1:,1:]@AX)))
print('RESULT third_main done')
