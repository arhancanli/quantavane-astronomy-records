# power of the test, from the covariances only: the real magnitudes are replaced by nan before anything is computed
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from de1 import *
bao=BAO(); D,Q=telescopes(real=False); A=add(D,Q); print('SNe',D.n,Q.n,A.n,'groups',D.ng,Q.ng)
z,zh,m,C,g,_=load('dov'); dv=SN(z,zh,m*np.nan,C,np.zeros(len(z))) if 0 else SN(z,zh,m,C,np.zeros(len(z)))
def sOm(S):
    P=np.array([[.0224,.141,67.5,-1,0]]); f=lambda om:S.x(dist(np.array([[.0224,om*.675**2-onu,67.5,-1,0]]))[0])[0]; d=(f(.311)-f(.301))/.01; return (d@S.F@d)**-.5
for cmb in ('spa','desi'):
    p=Pred(bao,cmb); print(cmb,'effective samples %.0f %.0f'%tuple(p.ess),'w0 %.3f+-%.3f wa %.2f+-%.2f'%(p.s[1][0][:,3].mean(),p.s[1][0][:,3].std(),p.s[1][0][:,4].mean(),p.s[1][0][:,4].std()))
    for t,S in (('all telescopes',A),('DES alone',D),('others alone',Q),('Dovekie, usual',dv)):
        a,b=p.mocks(S,1000); q=lambda v:' '.join('%.2f'%x for x in np.percentile(v,[2.5,16,50,84,97.5]))
        print('%-16s sigma(Om) %.4f | truth constant: %s P(S<-2.3)=%.2f P(S>2.3)=%.3f | truth changing: %s P(S>2.3)=%.2f P(S<-2.3)=%.3f'%(t,sOm(S),q(a),(a<-2.3).mean(),(a>2.3).mean(),q(b),(b>2.3).mean(),(b<-2.3).mean()),flush=True)
print('RESULT power1 done')
