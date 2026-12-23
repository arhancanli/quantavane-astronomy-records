# Fast inspiral-merger-ringdown model (IMRPhenomXAS, ripplegw) with the LVK-style deviation of the main ringdown tone:
# after the peak the wave is multiplied by exp(-(i dw + d(1/tau)) G(t)), G(t)=t-(1-exp(-k t))/k, so frequency and damping change smoothly (as in pSEOBNR).
import sys,os; H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,H+'/data/pkg/x')
os.environ.setdefault('XLA_FLAGS','--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1')
import jax; jax.config.update('jax_enable_x64',True); jax.config.update('jax_compilation_cache_dir',H+'/data/jaxcache'); jax.config.update('jax_persistent_cache_min_compile_time_secs',0.5)
import jax.numpy as jnp, numpy as np
from ripplegw.waveforms.cbc.IMRPhenomX.IMRPhenomXAS import gen_IMRPhenomXAS
from ripplegw.waveforms.cbc.IMRPhenomX.IMRPhenomX_utils import get_cutoff_fMs
MT=4.925490947641267e-6; FMIN=20.; KAP_F=float(os.environ.get('KAPF','0.10')); KAP_T=float(os.environ.get('KAPT','0.16'))
class Grid:
    def __init__(s,T=4,B=1024): s.T=T; s.B=B; s.n=T*B; s.f=np.arange(s.n)/T; s.tpk=T-1.0; s.t=np.arange(s.n)/B
def comps(Mc,q): m1=Mc*(1+q)**.2/q**.6; return m1,m1*q
def make(G):
    f=jnp.array(G.f); band=(f>=FMIN)&(f<1000.); fw=jnp.where(band,f,100.); t=jnp.array(G.t)-G.tpk; roll=jnp.exp(-2j*jnp.pi*f*G.tpk)
    taper=jnp.clip((f-FMIN)/2.,0,1)
    def gr(p):  # p=[Mc,q,c1,c2]; analytic (one-sided) spectrum, time origin at the segment's tpk
        m1,m2=comps(p[0],p[1]); eta=m1*m2/(m1+m2)**2
        return jnp.where(band,jnp.conj(gen_IMRPhenomXAS(fw,jnp.array([p[0],jnp.minimum(eta,.2499999),p[2],p[3],1000.,0.,0.]),20.))*1,0)
    def wf(p):  # p=[Mc,q,c1,c2,df,dtau]
        m1,m2=comps(p[0],p[1]); M=(m1+m2)*MT; fr,fd,_,_=get_cutoff_fMs(m1,m2,p[2],p[3]); fr=fr/M; fd=fd/M
        h=jnp.conj(gr(p))  # convention: h(f)=int h e^{-2 pi i f t}
        ht=jnp.fft.ifft(h*roll)*G.B  # analytic signal with peak near tpk
        a=jnp.where(jnp.abs(t)<.03,jnp.abs(ht),0); i=jnp.argmax(a); y0,y1,y2=a[i-1],a[i],a[i+1]; t0=t[i]+0.5*(y0-y2)/(y0-2*y1+y2)/G.B
        # only the ringdown is changed: Q = wave after the peak, continued beyond 20 M as the pure tone (keeps numerical leakage from being amplified)
        ic=jnp.clip(jnp.round((t0+20*M+G.tpk)*G.B).astype(int),0,G.n-1); wr=2*jnp.pi*fr; sr=2*jnp.pi*fd
        NW=320; i0=jnp.clip(i-2,0,G.n-NW); tw_=jax.lax.dynamic_slice(t,(i0,),(NW,)); hw=jax.lax.dynamic_slice(ht,(i0,),(NW,)); x=jnp.maximum(tw_-t0,0)
        g=lambda k: x-(1-jnp.exp(-k*x/M))*M/k
        dw=2*jnp.pi*fr*p[4]; ds=2*jnp.pi*fd*(1/(1+p[5])-1)
        Q=jnp.where(i0+jnp.arange(NW)<ic,hw,ht[ic]*jnp.exp((1j*wr-sr)*jnp.maximum(tw_-t[ic],0)))
        ht2=jax.lax.dynamic_update_slice(ht,hw+Q*jnp.where(tw_>t0,jnp.exp(1j*dw*g(KAP_F)-ds*g(KAP_T))-1,0),(i0,)); return jnp.fft.fft(ht2)/G.B*band, t0, fr, 1/(2*jnp.pi*fd)
    return wf
def make_lnl(G,wf):
    f=jnp.array(G.f); df=1/G.T; half=jnp.exp(1j*jnp.pi*f/G.B)
    def one(p,D,iS,tw):  # D: ndet x n one-sided data spectra, iS: 1/S (0 outside band), tw: half window
        h,t0,fr,ta=wf(p); hh=4*df*jnp.sum(jnp.abs(h)**2*iS,axis=1)
        x=4*df*D*jnp.conj(h)*iS/jnp.sqrt(hh)[:,None]
        z=jnp.fft.ifft(x,axis=1)*G.n; s=jnp.arange(G.n); sh=jnp.where(s<G.n//2,s,s-G.n)/G.B
        k=jnp.argmax(jnp.where(jnp.abs(sh)<=tw,jnp.abs(z),0),axis=1); tc=sh[k]
        zh=jnp.fft.ifft(x*half,axis=1)*G.n; dn=jnp.arange(x.shape[0]); zz=jnp.abs(jnp.stack([zh[dn,(k-1)%G.n],z[dn,k],zh[dn,k]],axis=1))
        L=jnp.log(zz); a=(L[:,0]+L[:,2]-2*L[:,1])/2; b=(L[:,2]-L[:,0])/2; u=jnp.clip(-b/(2*a),-1.5,1.5); lp=L[:,1]+b*u+a*u*u
        r2=jnp.exp(2*lp); st=jnp.log(1/jnp.sqrt(jnp.maximum(-2*a*r2,1e-6)))
        return .5*jnp.sum(r2)+jnp.sum(st)+1.5*jnp.log(jnp.sum(hh)),r2,tc+u*.5/G.B
    return one
AMAX=.99
def lnprior(p):  # LVK-like: uniform detector-frame component masses, isotropic uniform-magnitude spins projected on L, flat df,dtau
    Mc,q,c1,c2=p[0],p[1],p[2],p[3]
    return jnp.log(Mc)+.4*jnp.log1p(q)-1.2*jnp.log(q)+jnp.log(-jnp.log(jnp.maximum(jnp.abs(c1),1e-6)/AMAX))+jnp.log(-jnp.log(jnp.maximum(jnp.abs(c2),1e-6)/AMAX))
def psd(x,fs,t0,gps,G,ex=8.):
    from scipy.signal.windows import tukey
    w=tukey(G.T*fs,.2); n=G.T*fs; P=[]; 
    for a in range(0,len(x)-n+1,n//2):
        c=t0+(a+n/2)/fs
        if abs(c-gps)<ex+G.T/2: continue
        s=x[a:a+n]
        if np.isnan(s).any(): continue
        P.append(np.abs(np.fft.rfft((s-s.mean())*w))[:G.n]**2)
    P=np.array(P); k=len(P); med=np.median(P,axis=0)/np.log(2)  # overlap bias small
    return med*2/(fs*np.sum(w**2)),k
def seg(x,fs,t0,tp,G):
    from scipy.signal.windows import tukey
    n=G.T*fs; a=int(round((tp-G.tpk-t0)*fs)); s=x[a:a+n]; w=tukey(n,.2)
    return np.fft.rfft((s-s.mean())*w)[:G.n]/fs, t0+a/fs+G.tpk
