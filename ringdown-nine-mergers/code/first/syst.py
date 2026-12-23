# noise-free injections: same source once with my own model (XAS) and once with SEOBNRv4PHM (precession + higher tones). The difference is my waveform systematic.
import sys; sys.path.insert(0,__file__.rsplit('/',1)[0])
import json,os,time,numpy as np,run as R,jax.numpy as jnp,lal,lalsimulation as L
from scipy.signal.windows import tukey
H=R.m.H; G=R.G; T=json.load(open(H+'/data/targets.json')); FS=4096
def v4phm(p,sp1,sp2,inc,phi):
    m1,m2=[float(x) for x in R.m.comps(p[0],p[1])]
    hp,hc=L.SimInspiralChooseTDWaveform(m1*lal.MSUN_SI,m2*lal.MSUN_SI,*sp1,*sp2,1e9*lal.PC_SI,inc,phi,0,0,0,1/FS,12.,12.,lal.CreateDict(),L.SEOBNRv4PHM); return hp.data.data,hc.data.data
def place(x,i0):
    n=G.T*FS; o=np.zeros(n); k=int(G.tpk*FS); a=max(0,i0-k); b=min(len(x),i0+n-k); o[a-i0+k:b-i0+k]=x[a:b]; return np.fft.rfft(o*tukey(n,.2))[:G.n]/FS
def prec_params(rng):
    def s(): a=rng.uniform(0,.45); c=rng.uniform(-1,1); f=rng.uniform(0,2*np.pi); return [a*np.sqrt(1-c*c)*np.cos(f),a*np.sqrt(1-c*c)*np.sin(f),a*c]
    while True:
        c=rng.uniform(-1,1)
        if rng.random()<((1+6*c*c+c**4)/8)**1.5: break
    return s(),s(),float(np.arccos(c)),rng.uniform(0,2*np.pi)
if __name__=='__main__':
    grp,n=sys.argv[1],int(sys.argv[2]); t=time.time(); print('START',time.ctime(),flush=True)
    for k in range(n):
        for d in T:
            if d['group']!=grp or not d['pass'] or d['name'] in('GW150914','GW231226_101520'): continue
            if not all(os.path.exists(f"{H}/data/strain/{d['name']}_{i}.npz") for i in('H1','L1')): continue
            fs=[f"{H}/data/inj/{g}_{d['name']}_{k}.npz" for g in('zx','ze')]
            if os.path.exists(fs[1]): continue
            P=R.prep(d['name'],d['gps']); I=np.array([P[i][4] for i in('H1','L1')]); rng=np.random.default_rng([k,int(d['gps']),99]); q=rng.uniform(.125,1)**(1/3); s1,s2,inc,phi=prec_params(rng); p=[d['Mc']*(1+rng.normal(0,.03)),q,s1[2],s2[2]]; psi=rng.uniform(0,np.pi,2); F=rng.uniform(.6,1.4,2)
            hp,hc=v4phm(p,s1,s2,inc,phi); i0=int(np.argmax(hp**2+hc**2)); he=np.array([place(np.cos(2*a)*hp+np.sin(2*a)*hc,i0) for a in psi]); hx=np.array(R.wfj(jnp.array(p+[0.,0.]))[0]); hx=np.array([hx,hx])
            for fn,h in zip(fs,(hx,he)):
                s2_=np.array([4/G.T*np.sum(abs(h[j])**2*I[j]) for j in(0,1)]); h=h/np.sqrt(s2_)[:,None]*F[:,None]; D=h*d['snr']/np.sqrt((F**2).sum())
                o=R.sample(D,I,[d['Mc'],d['q'],0,0],nb=250,ns=450,tw=.03,seed=k); np.savez_compressed(fn,s=o['s'][::8].astype(np.float32),p=p,spins=s1+s2,inc=inc,rhat=o['rhat'],r2=o['r2'].mean(0)); print(os.path.basename(fn),'q %.2f inc %.2f chip-ish %.2f'%(q,inc,np.hypot(*s1[:2])),'dtau',R.q(o['s'][:,5]),'df',R.q(o['s'][:,4]),'snr %.1f'%np.sqrt(o['r2'].sum(1).max()),'%.0fs'%(time.time()-t),flush=True)
    print('RESULT done',time.ctime(),flush=True)
