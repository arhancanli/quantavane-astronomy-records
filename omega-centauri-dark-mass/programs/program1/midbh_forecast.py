import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from midbh_df import *
t0=time.time(); rng=np.random.default_rng(20261224)
Rg=np.array([.05,.15,.3,.5,.75,1.,1.4,1.9,2.5,3.2,4.,5.,6.5,8.,10.5])
Ms=np.concatenate([[1.,3e3],np.geomspace(5e3,4e5,24)]); As=np.array([1e-4,.003,.006,.01,.015,.02,.03,.045,.07,.1,.15,.25,.5,1.,1.85,3.])
ps=[(-.5,1.),(0.,1.),(.25,1.),(0.,.5),(0.,2.)]
NB=0.0035; vbg=300.   # foreground: fast stars per arcsec^2 with v>62, flat to 300 km/s
T=np.empty((len(ps),len(Ms),len(As),len(Rg),130),dtype=np.float32)
for ip,(p,A) in enumerate(ps):
    m=Model(p=p,A=A)
    for i,M in enumerate(Ms):
        for j,a in enumerate(As): T[ip,i,j]=m.table(M,a,Rg)
print('tables',T.shape,'%.0f s'%(time.time()-t0),flush=True)
v=m.v; Rn=lambda R: R
N3,N10=160,2090   # stars with good motions in R<3 and 3<R<10 (Haeberle 2024: 2090 in 3-10)
dens=(N3+N10)/(np.pi*100.); eps=NB/dens/(1-62/vbg)/vbg
def interpR(tab,R):  # tab [...,nR,nv] -> for each star row by linear interpolation in R
    k=np.clip(np.searchsorted(Rg,R)-1,0,len(Rg)-2); w=np.clip((R-Rg[k])/(Rg[k+1]-Rg[k]),0,1); return k,w
def mock(M,a,p=0.,A=1.,n=N3+N10):
    R=10*np.sqrt(rng.random(n)); mm=Model(p=p,A=A); tab=mm.table(M,a,Rg); k,w=interpR(tab,R)
    pr=(tab[k]*(1-w[:,None])+tab[k+1]*w[:,None])*2; c=np.cumsum(pr,1); c/=c[:,-1:]; u=rng.random(n)
    iv=(c<u[:,None]).sum(1); bg=rng.random(n)<eps*vbg; vv=v[np.clip(iv,0,129)]; vv[bg]=rng.random(bg.sum())*259; return R,vv
def lnL(R,vv,off=(0,0),th=None):
    k,w=interpR(None,R); iv=np.clip((vv/2).astype(int),0,129)
    P=T[:,:,:,k,iv]*(1-w)+T[:,:,:,k+1,iv]*w
    return np.log(P*(1-eps*vbg)+eps).sum(-1)
def summ(L):
    # profile over (p,A); L[ip,iM,ia]
    P=L.max(0); mx=P.max(); iM,ia=np.unravel_index(P.argmax(),P.shape); pa=P.max(0); pM=P[:, :].max(1)
    def ul(d): ok=np.where(2*(mx-pa)<d)[0]; return As[ok.max()]
    okM=np.where(2*(mx-pM)<1)[0]; ok99=np.where(2*(mx-pM)<5.41)[0]
    ext=P[:,As>=.1].max(); pt=P[1:,0].max(); none=P[0].max()
    return Ms[iM],As[ia],Ms[okM.min()],Ms[okM.max()],Ms[ok99.min()],Ms[ok99.max()],ul(2.71),ul(5.41),mx-ext,mx-pt,mx-none
truth=dict(point45k=(4.5e4,1e-4),point25k=(2.5e4,1e-4),swarm45k_003=(4.5e4,.03),swarm45k_01=(4.5e4,.1),swarm45k_02=(4.5e4,.2),dark250k_185=(2.5e5,1.85),none=(1.,1e-4))
nm=int(sys.argv[1]) if len(sys.argv)>1 else 20
print('case               Mbest  M68lo  M68hi  M99lo  M99hi  a95  a99  dlnL(max-best with a>=0.1) dlnL(max-point) dlnL(max-none); nfast3 nfast10 ; median over mocks, [16,84] of a99')
for nme,(M,a) in truth.items():
    S=[];F=[]
    for q in range(nm):
        R,vv=mock(M,a); S.append(summ(lnL(R,vv))); F.append([((vv>62)&(R<3)).sum(),((vv>62)&(R>=3)).sum()])
    S=np.array(S); md=np.median(S,0); F=np.array(F)
    print('%-14s'%nme,' '.join('%.3g'%x for x in md),'; nfast %.1f %.1f'%tuple(F.mean(0)),'; a99 16-84 %.3g-%.3g'%tuple(np.percentile(S[:,7],[16,84])),'; frac 2dlnL(point)>9: %.2f  frac a>=0.1 rejected at 2dlnL>9: %.2f'%((2*S[:,9]>9).mean(),(2*S[:,8]>9).mean()),flush=True)
print('DONE %.0f s'%(time.time()-t0))
