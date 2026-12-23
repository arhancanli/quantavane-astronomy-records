# waveforms.py: waveform bank: SEOBNRv4_opt, l=|m|=2, aligned equal spins; stored as log amplitude (peak 0) and phase on a grid of t/M; resumable
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from lib import *
import lal, lalsimulation as LS
QG=np.array([1.,.85,.7,.57,.45,.35]); CG=np.round(np.arange(-.7,.86,.1),2); XG=np.r_[np.arange(-9000,-1000,8.),np.arange(-1000,-150,1.),np.arange(-150,130,.25)]
def one(q,c,M=60.):
    m1=M/(1+q); m2=M-m1; hp,hc=LS.SimInspiralChooseTDWaveform(m1*lal.MSUN_SI,m2*lal.MSUN_SI,0,0,c,0,0,c,1e6*lal.PC_SI,0,0,0,0,0,1/16384,9.,9.,None,LS.SEOBNRv4_opt)
    h=hp.data.data-1j*hc.data.data; t=np.arange(len(h))/16384; a=np.abs(h); k=int(a.argmax()); d=.5*(a[k-1]-a[k+1])/(a[k-1]-2*a[k]+a[k+1]); x=(t-(k+d)/16384)/(M*MS); ph=np.unwrap(np.angle(h)); ph-=np.interp(0,x,ph); la=np.log(np.maximum(a/a[k],1e-9)); return np.interp(XG,x,la,left=-30),np.interp(XG,x,ph)
fn=D+'/bank.npz'
if __name__=='__main__':
    t=time.time(); A=np.zeros((len(QG),len(CG),len(XG)),np.float32); P=np.zeros((len(QG),len(CG),len(XG)))
    for i,q in enumerate(QG):
        for j,c in enumerate(CG): A[i,j],P[i,j]=one(q,c)
        print('q',q,'%.0f s'%(time.time()-t),'first x with signal',XG[np.argmax(A[i]>-20,1)].min(),flush=True)
    np.savez(fn,A=A,P=P,q=QG,c=CG,x=XG); print('RESULT',A.shape,'finite',np.isfinite(A).all() and np.isfinite(P).all())
