import sys; sys.path.insert(0,sys.path[0] if sys.path and sys.path[0] else ''); import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from de1 import *
for q in R['chk']:
    H0,w0,wa,ob,obc=q['p']; P=np.array([[ob,obc,H0,w0,wa]]); DM,rd,th=dist(P); d=DM@Wn(np.array(q['z'])).T
    print('CAMB',q['p'],'theta %.6f/%.6f rd %.4f/%.4f'%(th[0],q['theta'],rd[0],q['rd']),'DM err %.1e'%np.abs(d[0]/q['DM']-1).max(),'H err %.1e'%np.abs(100*np.sqrt(E2h2(np.array(q['z']),obc,(H0/100)**2,w0,wa))/q['H']-1).max())
bao=BAO(); pub={'BAO':1.7,'BAO+desi':2.4,'BAO+spa':1.88,'BAO+pp':1.7,'BAO+un3':2.7,'BAO+des5':3.3,'BAO+spa+un31':2.43}
def line(t,cmb,sn):
    a=fit(bao,cmb,sn,0); b=fit(bao,cmb,sn,1); d=a[0]-b[0]; print('%-16s dchi2 %.2f  %.2f sigma'%(t,-d,sig(d)),'published',pub.get(t,'-'),'| LCDM chi2 %.1f Om %.4f H0 %.2f'%(a[0],a[1][1]/(a[1][2]/100)**2+onu/(a[1][2]/100)**2,a[1][2]),'| w0 %.3f wa %.3f'%tuple(b[1][3:]),flush=True)
line('BAO',None,None); line('BAO+desi','desi',None); line('BAO+spa','spa',None)
for s in sys.argv[1:]:
    z,zh,mu,C,g,_=load(s); S=SN(z,zh,mu,C,np.zeros(len(z))); a=fit(None,None,S,0) if 0 else None
    line('BAO+'+s,None,S); line('BAO+desi+'+s,'desi',S); line('BAO+spa+'+s,'spa',S)
print('RESULT check1 done')
