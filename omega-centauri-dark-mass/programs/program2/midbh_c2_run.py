"""usage: midbh_c2_run.py TAG variant [variant...]; one npz per variant in ../out"""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from midbh_c2_fit import *
OUT=os.path.dirname(os.path.abspath(__file__))+'/../out/'
Ms=np.array([1e4,1.4e4,1.7e4,2e4,2.3e4,2.6e4,3e4,3.4e4,3.9e4,4.5e4,5.3e4,6.5e4,9e4,1.4e5]); As=np.array([1e-3,.01,.015,.02,.025,.03,.045,.07,.12,.25,.6])
CL=[(64,25.),(68,22.5),(72,20.5)]
C1=lambda x,y: np.array([(x,y)],float)
V=dict(acc=dict(acc='ACDEF'),accA=dict(acc='A'),accHB=dict(acc='ACDEF',cen=C1(.05,.44)),ejectAC=dict(lbg=1/300.),accnoCv=dict(los='ADEF',acc='ADEF'),pm=dict(los=''),base={},noCv=dict(los='ADEF'),noC=dict(drop='C'),noA=dict(drop='A'),noAC=dict(drop='AC'),noK=dict(drop='D'),formal=dict(scale=1.),eject=dict(lbg=1/300.),flat=dict(prior=0.),
 cAvdM=dict(cen=C1(0,0)),cHB=dict(cen=C1(.05,.44)),cH24=dict(cen=C1(.65,.42)),cGold=dict(cen=C1(.41,.35)),cH24min=dict(cen=C1(-.35,.225)),all10=dict(los='ABCDEFHJL'))
for spec in sys.argv[1:]:
    nm,*op=spec.split(':'); sh='plummer'; mono='mono' in op; t0=time.time()
    for q in ('jaffe','hernquist'):
        if q in op: sh=q
    cls=CL if 'short' not in op else [(64,23.5),(68,23.5),(72,20.5)]
    M2=2.5e5 if 'wide' in op else 0.
    d=real(**V[nm]); L,info=scan(d,Ms,As,sh,cls,M2=M2,mono=mono,keep=True,it=50); m=L.max(); P=2*(m-L.max(0)); b=np.unravel_index(L.argmax(),L.shape); T=scan(d,[1.],[1e-3],'plummer',cls,M2=M2,mono=mono,it=50)[0].max()
    np.savez(OUT+'fit_'+spec.replace(':','_')+'.npz',L=L,Ms=Ms,As=As,cls=np.array(cls),none=T,cen=info[b][0],w=info[b][1])
    print('RESULT %s n %d max %.2f at M %.3g a %.3g cl %s cen %s w %s | none %.1f'%(spec,d.n,m,Ms[b[1]],As[b[2]],cls[b[0]],info[b][0],info[b][1].round(1),2*(m-T)))
    print('  by a',dict(zip(As.tolist(),P.min(0).round(1).tolist()))); print('  by M',dict(zip(Ms.astype(int).tolist(),P.min(1).round(1).tolist())),'%.0f s'%(time.time()-t0),flush=True)
print('RESULT all done')
