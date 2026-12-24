# first_fit.py: program 1. Own sums and an own random walk; shares only the table of bursts with share_fit.c.
#   python first_fit.py printed     share with the formulas printed in Connor et al. 2025 (two log-normal gas parts, baselines 0.827 and 0.138), host median and width free, halo 30
#   python first_fit.py direct      the partition-free estimate (their equations 4 to 6)
#   python first_fit.py free        one-parameter gas form, everything free: the same question as the main fit of share_fit.c
#   python first_fit.py places      where the bursts lie in the published distribution, numbers held fixed
import sys,time
import numpy as np
from scipy.special import ndtr
from scipy.optimize import brentq
from scipy.stats import kstest,norm
from astropy.cosmology import Planck18 as PL
import astropy.units as u, astropy.constants as con
from share_common import rows,old_rows,simtable
q=lambda x,p,qs=(.16,.5,.84): [float(np.interp(k,np.cumsum(p)/np.sum(p),x)) for k in qs]
zz=np.linspace(0,3,3001); Iz=np.r_[0,np.cumsum(((1+zz[1:])/PL.efunc(zz[1:])+(1+zz[:-1])/PL.efunc(zz[:-1]))/2*np.diff(zz))]
K0=(3*con.c*PL.Ob0*PL.H0/(8*np.pi*con.G*con.m_p)).to(u.pc/u.cm**3).value*.875                        # helium 25 percent by mass here, 24.3 in the other program
gz=lambda z:K0*np.interp(z,zz,Iz)
def arr(R,disc='disc_ne2001'): return [np.array([float(r[k]) for r in R]) for k in('redshift','dispersion',disc,'search_limit')]
SETS={'the 68':lambda:rows(),'strict 60':lambda:rows(lambda r:r['strict']=='1'),'2025 fit 59':old_rows}
# ---- the printed formulas
def pcos(z,fI,fX,sim,h=4.,top=2000.,nt=81):
    mx,my,sx,sy,r=sim(z); mx+=np.log(fX/.138); my+=np.log(fI/.827); t=np.linspace(-4.8,4.8,nt); w=np.exp(-t*t/2); w/=w.sum(); x=np.exp(mx+sx*t)
    d=np.arange(0,top+h/2,h)[None,:]-x[:,None]; F=ndtr((np.log(np.maximum(d,1e-300))-(my+r*sy*t)[:,None])/(sy*np.sqrt(1-r*r))); F[d<=0]=0
    return np.diff(w@F)
def hcdf(D,z,mu,sg): return np.where(D>0,ndtr((np.log(np.maximum(D,1e-300)*(1+z))-mu)/sg),0.)
def printed(tag):
    sim=simtable(); z,D,ne,M=arr(SETS[tag]()); D=D-ne-30; h=4.; S=np.arange(.44,1.45,.04); mu=np.arange(2.25,6.51,.125); sg=np.r_[np.arange(.1,1.3,.08),1.4,1.7,2.1,2.6]; W=np.gradient(sg)
    MM,SS=[a.ravel() for a in np.meshgrid(mu,sg,indexing='ij')]; L=np.zeros((len(S),len(MM)))
    for zi,Di,Mi in zip(z,D,M):
        P=np.array([pcos(zi,.76*s,.15*s,sim,h) for s in S]); c=(np.arange(P.shape[1])+.5)*h
        H=lambda X: hcdf(X[None,:],zi,MM[:,None],SS[:,None]); L+=np.log(np.maximum(P@(H(Di-c+h/2)-H(Di-c-h/2)).T/h/(P@H(Mi-c).T),1e-12))
    P=np.exp(L-L.max())*np.tile(W,len(mu))[None]; p=P.sum(1); f=.91*S; ff=np.arange(f[0],f[-1],.002); pp=np.exp(np.interp(ff,f,np.log(np.maximum(p,1e-300)))); a=q(ff,pp); pm=P.sum(0).reshape(len(mu),-1)
    print('RESULT printed | %s | n %d | share %.3f (%.3f to %.3f), 5 percent mark %.3f, chance below 0.70 %.1e | host mu %.2f sigma %.2f'%(tag,len(z),a[1],a[0],a[2],q(ff,pp,[.05])[0],pp[ff<.7].sum()/pp.sum(),q(mu,pm.sum(1))[1],q(sg,pm.sum(0))[1]),flush=True)
def places(tag):
    sim=simtable(); z,D,ne,M=arr(SETS[tag]()); D=D-ne-30; h=2.; v=[]
    for zi,Di,Mi in zip(z,D,M):
        P=pcos(zi,.76,.15,sim,h,nt=161); c=(np.arange(len(P))+.5)*h; v.append(float(P@hcdf(Di-c,zi,4.90,.53)/(P@hcdf(Mi-c,zi,4.90,.53))))
    v=np.array(v); g=norm.ppf(np.clip(v,1e-6,1-1e-6)); l=g.mean()*len(v)**.5
    print('RESULT places | %s | n %d | below 0.05: %d, above 0.95: %d | location p %.3f, KS p %.3f'%(tag,len(v),(v<.05).sum(),(v>.95).sum(),2*norm.sf(abs(l)),kstest(v,'uniform').pvalue),flush=True)
# ---- partition-free
def direct(tag):
    z,D,ne,M=arr(SETS[tag]()); D=D-ne-30; fd=np.arange(.4,1.401,.01); H=np.arange(0,500,5.); S=np.arange(20,600,8.); L=np.zeros((len(fd),len(H),len(S)))
    for zi,Di,ni in zip(z,D,ne):
        s2=15**2+(.1*ni)**2+(.01*gz(zi)*.9)**2+(S/(1+zi))**2; r=Di-fd[:,None]*gz(zi)-H[None,:]/(1+zi); L+=-.5*(r[...,None]**2/s2+np.log(s2))
    P=np.exp(L-L.max()); a=q(fd,P.sum((1,2))); print('RESULT direct | %s | n %d | share %.3f (%.3f to %.3f)'%(tag,len(z),a[1],a[0],a[2]),flush=True)
# ---- one-parameter gas form, everything free; walk with 24 walkers that move along lines between each other
def shape(x,s,C): y=x**-3.-C; return -y*y/(18*s*s)-3*np.log(x)
LX=np.exp(np.linspace(np.log(.02),np.log(3000),3001)); 
def c0(s):
    def f(C): e=shape(LX,s,C); w=np.exp(e-e.max())*LX; return (w*LX).sum()/w.sum()-1
    return brentq(f,-60*(1+3*s)-60,9.)
def free(tag,steps=900,seed=11,disc='disc_ne2001'):
    z,D,ne,M=arr(SETS[tag](),disc); g=gz(z); rng=np.random.default_rng(seed); t0=time.time(); n=len(z)
    lsg=np.linspace(np.log(.1/np.sqrt(z.max())),np.log(.5/np.sqrt(z.min())),90); Ct=np.array([c0(np.exp(a)) for a in lsg]); x=np.r_[np.linspace(.03,3,298),np.linspace(3.05,14,220)]; dx=np.gradient(x)
    T=np.array([shape(x,np.exp(a),C) for a,C in zip(lsg,Ct)]); T=np.exp(T-T.max(1)[:,None]); T/= (T*dx).sum(1)[:,None]; CT=np.cumsum(T*dx,1)-T*dx/2      # density and running sum for each width
    xe=x; pos=lambda v: np.where(v<3,(v-.03)/.01,297+(v-3)/.05*1.0)                                                                                             # place on the two-part grid
    pq=(np.arange(80)+.5)/80; tq=norm.ppf(pq); gn,gw=np.polynomial.hermite_e.hermegauss(7); gw=gw/gw.sum(); i0=np.arange(n)[:,None]
    def look(A,j,f,v):                                                                                                                                             # two-way linear interpolation
        k=np.clip(pos(v),0,len(x)-1.001); a=k.astype(int); b=k-a; J=j[:,None]; F=f[:,None]
        return ((1-F)*(A[J,a]*(1-b)+A[J,a+1]*b)+F*(A[J+1,a]*(1-b)+A[J+1,a+1]*b))*(v>.03)
    def lp(t):
        sh,F,mu,sg,ha,gr=t
        if not(.1<sh<1.6 and .1<F<.5 and 0<mu<7 and .1<sg<3 and 10<ha<60 and 0<gr<1.5): return -np.inf
        l=(np.log(F/np.sqrt(z))-lsg[0])/(lsg[1]-lsg[0]); j=np.clip(l.astype(int),0,len(lsg)-2); f=l-j; H=np.exp(mu+sg*tq)[None,:]*((1+z)**(gr-1))[:,None]; s=np.sqrt((.1*ne)**2+225)
        d=(D-ne-ha)[:,None,None]+s[:,None,None]*gn[None,None,:]-H[:,:,None]; v=(d/(sh*g)[:,None,None]).reshape(n,-1); w=np.tile(gw,len(tq))/len(tq)
        num=(look(T,j,f,v)*w).sum(1)/(sh*g); den=look(CT,j,f,(M-ne-ha)[:,None]/(sh*g)[:,None]-H/(sh*g)[:,None]).mean(1)
        return float(np.log(np.maximum(num/np.maximum(den,1e-12),1e-12)).sum())
    N=24; X=np.array([1.05,.3,4.4,.95,33,.8])+rng.normal(size=(N,6))*np.array([.08,.05,.15,.1,6,.2]); X[:,1]=np.clip(X[:,1],.12,.48); L=np.array([lp(a) for a in X]); out=[]
    for it in range(steps):
        for h in (0,1):
            I=np.arange(h,N,2); J=np.arange(1-h,N,2)
            for i in I:
                y=X[rng.choice(J)]; a=(1+rng.random())**2/2; p=y+a*(X[i]-y); l=lp(p)
                if np.log(rng.random()+1e-300)<5*np.log(a)+l-L[i]: X[i],L[i]=p,l
        if it>=steps//4: out.append(X.copy())
    A=np.array(out); B=A.reshape(-1,6); a=np.percentile(B,[16,50,84],axis=0); s=B[:,0]
    print('RESULT free | %s, %s | n %d | share %.3f (%.3f to %.3f), 5 percent mark %.3f, chance below 0.70 %.4f, below 0.80 %.4f | scatter F %.2f, host mu %.2f sigma %.2f, halo %.0f, growth %.2f | halves %.3f %.3f | best ln L %.2f | %.0f s'%(tag,disc[5:],n,a[1,0],a[0,0],a[2,0],np.percentile(s,5),(s<.7).mean(),(s<.8).mean(),*a[1,1:],np.median(A[:len(A)//2,:,0]),np.median(A[len(A)//2:,:,0]),L.max(),time.time()-t0),flush=True)
if __name__=='__main__':
    m=sys.argv[1]; t=[a for a in sys.argv[2:] if not a.startswith('seed=')] or list(SETS); sd=[int(a[5:]) for a in sys.argv[2:] if a.startswith('seed=')]
    for k in t: free(k,seed=sd[0]) if m=='free' and sd else dict(printed=printed,direct=direct,free=free,places=places)[m](k)
