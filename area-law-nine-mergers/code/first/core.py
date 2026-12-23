# second program. A: damped sinusoid after peak+X M (time domain, truncated likelihood), Kerr prediction only from data BEFORE that time.
# B: full signal with the damping time of the ring-down ansatz (tanh form, continuous at the peak) set free.
import numpy as np,json,os,sys,time
from scipy.linalg import toeplitz,cholesky,solve_triangular
from scipy.signal import firwin,butter,sosfiltfilt,fftconvolve,get_window
from scipy.special import ive
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); D=H+'/data'; MS=4.925490947641267e-6
T=dict(np.load(D+'/table_T.npz')); Q=dict(np.load(D+'/qnm.npz'))
def basis(eta,chi,deg): 
    a,b=deg; x=(eta-0.17)/0.08; y=chi/0.95
    return np.array([x**i*y**j for i in range(a+1) for j in range(b+1)]).T
def eta_of(q): return q/(1+q)**2
class Wave:
    def __init__(s,T): s.T=T; s.x=T['x']; s.deg=tuple(T['deg']); s.i0=int(np.argmin(abs(s.x)))
    def coef(s,q,chi):
        e=eta_of(q); B=basis(e,chi,s.deg); return B@s.T['clnA'],(B@s.T['cphi'])/e[:,None],B@s.T['cpar']
    def modes(s,Mtot,q,chi,df,dt,times):
        """times: (n,nt) seconds after the peak; returns complex h, amplitude 1 at the peak"""
        lA,ph,p=s.coef(q,chi); n=len(q); out=np.empty(times.shape,complex); mf,xf=final(q,chi); w,tau=kerr(xf); w=w/mf; tau=tau*mf
        for k in range(n):
            x=times[k]/(Mtot[k]*MS); a=np.interp(x,s.x,lA[k]); f=np.interp(x,s.x,ph[k])
            if df[k]!=0 or dt[k]!=0:
                j=x>0; X=x[j]; c1,c2,d1,d2,wp=p[k]; c1=np.exp(c1); d1=np.exp(d1); d2=np.exp(d2)
                def lam(t): return -X/t+np.log(np.maximum(1e-9,np.cosh(c2)**2/(t*c1)*np.tanh(c1*X+c2)+1-np.cosh(c2)*np.sinh(c2)/(t*c1)))
                def pha(W): return W*X+(W-wp)*(1+d2)/(d1*d2)*np.log((1+d2*np.exp(-d1*X))/(1+d2))
                a[j]+=lam(tau[k]*(1+dt[k]))-lam(tau[k]); f[j]+=pha(w[k]*(1+df[k]))-pha(w[k])
            out[k]=np.exp(a-1j*f)
        return out
def final(q,chi):
    e=eta_of(q); B=basis(e,chi,(4,5)); return B@T['cmf'],B@T['cxf']      # Mf/Mtot, spin
def kerr(xf): return np.interp(xf,Q['a'],Q['w']),np.interp(xf,Q['a'],Q['tau'])   # Mf*omega, tau/Mf
_c=np.linspace(-.999,.999,1999); _p=-np.log(np.abs(_c)+1e-4); _p/=_p.sum(); _m=np.convolve(_p,_p); _mx=np.linspace(-.999,.999,len(_m))
def lpchi(c): return np.interp(c,_mx,np.log(_m/_m.max()+1e-12))
def lprior(P,nd=2):                                     # Mc,q,chi,tH,tL (+df,dt): uniform detector-frame component masses, isotropic spins
    Mc,q,c=P[:,0],P[:,1],P[:,2]; ok=(Mc>12)&(Mc<130)&(q>.2)&(q<=1)&(abs(c)<.9)
    if P.shape[1]>3+nd: ok&=(abs(P[:,3+nd])<.4)&(P[:,4+nd]>-.8)&(P[:,4+nd]<2)
    with np.errstate(all='ignore'): v=np.log(Mc)+.4*np.log1p(q)-1.2*np.log(q)+lpchi(np.clip(c,-.9,.9))
    return np.where(ok,v,-np.inf)
def mtot(Mc,q): return Mc*(1+q)**1.2/q**.6
def hp(x): return sosfiltfilt(butter(8,12.5,'high',fs=4096,output='sos'),x)      # zero phase; the signals have nothing below 10 Hz
def decim(x,r,fp): h=firwin(20*r*2+1,fp,fs=4096,window=('kaiser',6.)); return fftconvolve(x,h,mode='same')
class Det:
    """one detector: strain around the event, own noise covariance from off-source data"""
    def __init__(s,name,ifo,gps,src=None):
        z=np.load(src or f'{H}/../data/strain/{name}_{ifo}.npz'); s.x=np.nan_to_num(z['x'].astype(float))*1e21; s.t0=float(z['t0'])-gps; s.bad=np.isnan(z['x']).mean(); s.gps=gps; s.st={}; s.key=f'{name}_{ifo}'
    def stream(s,r):
        if r not in s.st:
            fs=4096/r; y=decim(hp(s.x),r,.41*fs)[::r]; t=s.t0+np.arange(len(y))/fs; s.st[r]=(t,y,s.acf(t,y,fs))
        return s.st[r]
    def acf(s,t,y,fs):
        n=int(16*fs); w=get_window('hann',n); w/=np.sqrt((w**2).mean()); P=[]
        for i in range(0,len(y)-n+1,n//2):
            a,b=t[i],t[i+n-1]
            if b<-6 or a>6: P.append(np.abs(np.fft.rfft((y[i:i+n]-y[i:i+n].mean())*w))**2/n)
        P=np.array(P); f=np.fft.rfftfreq(n,1/fs); j=(f>25)&(f<.4*fs); med=np.median(P,0); score=np.array([np.mean(p[j]/med[j]) for p in P]); keep=score<np.median(score)*1.25; s.nseg=(int(keep.sum()),len(P)); S=P[keep].mean(0)
        hi=f>.39*fs; S[hi]=np.maximum(S[hi],np.median(S[(f>.33*fs)&(f<.39*fs)])); ref=np.median(S[(f>18)&(f<24)]); lo=f<18; S[lo]=np.maximum(S[lo],ref*(1+100*np.minimum(1,(18-f[lo])/6)))
        return np.fft.irfft(S,n)
    def white(s,r,a,b,cache={}):
        """samples a<=t<b: returns their times, whitened data and the inverse Cholesky factor"""
        t,y,R=s.stream(r); i=np.searchsorted(t,a-1e-9); j=np.searchsorted(t,b-1e-9); n=j-i
        key=(s.key,r,n)
        if key not in cache: cache[key]=solve_triangular(np.linalg.cholesky(toeplitz(R[:n])),np.eye(n),lower=True)
        Li=cache[key]; return t[i:j],Li@y[i:j],Li
def lnmarg(y,Hr,Hi):
    """log likelihood ratio for amplitude flat, phase flat; y (n), Hr,Hi (n,k) whitened. Also rho^2 and the version flat in both quadratures"""
    a=(Hr**2).sum(0); c=(Hi**2).sum(0); b=(Hr*Hi).sum(0); u=y@Hr; v=y@Hi; d=np.maximum(a*c-b*b,1e-300); r2=(c*u*u-2*b*u*v+a*v*v)/d
    return r2/2+np.log(ive(0,r2/4))-.25*np.log(d),r2,r2/2-.5*np.log(d)
class Like:
    def __init__(s,dets,wv,r,seg): s.d=dets; s.wv=wv; s.W=[d.white(r,a,b) for d,(a,b) in zip(dets,seg)]
    def __call__(s,P,full=False):
        n=len(P); M=mtot(P[:,0],P[:,1]); z=np.zeros(n); nd=len(s.W); df=P[:,3+nd] if P.shape[1]>3+nd else z; dt=P[:,4+nd] if P.shape[1]>3+nd else z; L=np.zeros(n); R=[]
        for k,(t,y,Li) in enumerate(s.W):
            h=s.wv.modes(M,P[:,1],P[:,2],df,dt,t[None,:]-P[:,3+k][:,None]); X=Li@np.concatenate([h.real,h.imag]).T; l,r2,_=lnmarg(y,X[:,:n],X[:,n:]); L+=l; R.append(r2)
        return (L,np.array(R)) if full else L
    def post(s,P):
        lp=lprior(P,len(s.W)); ok=np.isfinite(lp); out=np.full(len(P),-np.inf)
        if ok.any(): out[ok]=lp[ok]+s(P[ok])
        return out
def stretch(f,P,n,rng,burn=.35,thin=4):
    m,d=P.shape; lp=f(P); lp=np.where(np.isfinite(lp),lp,-1e30); keep=[]; acc=0
    for it in range(n):
        for h in (0,1):
            I=np.arange(h,m,2); J=np.arange(1-h,m,2)
            if rng.random()<.5: z=(1+rng.random(len(I)))**2/2; o=P[rng.choice(J,len(I))]; new=o+z[:,None]*(P[I]-o); lq=(d-1)*np.log(z)
            else: a=P[rng.choice(J,len(I))]; b=P[rng.choice(J,len(I))]; new=P[I]+(a-b)*(1. if rng.random()<.1 else 2.38/np.sqrt(2*d))+rng.normal(0,1e-6,(len(I),d)); lq=0
            l=f(new); l=np.where(np.isfinite(l),l,-1e30); ok=np.log(rng.random(len(I)))<l-lp[I]+lq; P[I[ok]]=new[ok]; lp[I[ok]]=l[ok]; acc+=ok.mean()/2
        if it>=burn*n and it%thin==0: keep.append(np.c_[P.copy(),lp])
    return np.array(keep),acc/n
def rhat(C): x=C[:,:,:-1]; n=len(x)//2; m=np.array([x[:n].mean((0,1)),x[n:].mean((0,1))]); return np.abs(m[0]-m[1])/x.std((0,1))
def ball(b,m,rng,s): P=b+rng.normal(size=(m,len(b)))*s; P[:,1]=np.clip(P[:,1],.25,.999); return P
def fitgr(dets,wv,Mc0,rng,seg=(-1.2,.12),t0s=(0.,0.),qx=(.85,.0)):
    """peak times and mass from a relativity fit to everything; used only to fix the start times"""
    L=Like(dets,wv,4,[seg]*len(dets)); best=None
    for scale in (.85,.93,1.,1.08,1.18):          # coarse: mass scan, time scan per detector (likelihood factorises)
        g=np.arange(-.06,.0601,.0008); P=np.tile([Mc0*scale,*qx]+[0.]*len(dets),(len(g),1)); 
        for k in range(len(dets)): P[:,3+k]=g+t0s[k]
        _,R=L(P,True); i=R.argmax(1); v=R.max(1).sum()
        if best is None or v>best[0]: best=(v,[Mc0*scale,*qx]+[g[j]+t0s[k] for k,j in enumerate(i)])
    P=ball(np.array(best[1]),40,rng,np.array([1.5,.08,.08]+[.0006]*len(dets))); C,a=stretch(L.post,P,260,rng,.6,2); X=C.reshape(-1,C.shape[2]); b=X[X[:,-1].argmax(),:-1]; _,R=L(b[None],True); return b,np.sqrt(R[:,0]),X,L

import copy
def inject(det,toff,fun):
    """new detector object: signal fun(t) added around toff in off-source noise; its time zero is the injected one; same covariance"""
    o=copy.copy(det); o.st={}; o.stream0=det; t=det.t0+np.arange(len(det.x))/4096; j=abs(t-toff)<3; x=det.x.copy(); x[j]+=fun(t[j]-toff); o.x=x
    for r in (4,2): R=det.stream(r)[2]; y=decim(hp(x),r,.41*4096/r)[::r]; o.st[r]=(det.stream(r)[0]-toff,y,R)
    return o
