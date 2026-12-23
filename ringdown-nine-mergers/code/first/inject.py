# injections into real off-source noise. usage: inject.py group ncat dtau tag  (resumable; one npz per injection)
import sys; sys.path.insert(0,__file__.rsplit('/',1)[0])
import json,os,time,numpy as np,run as R,jax.numpy as jnp
H=R.m.H; G=R.G; T=json.load(open(H+'/data/targets.json'))
def noise(P,ifo,gps,rng):
    x,fs,t0,S,iS,k=P[ifo]; 
    while True:
        tp=rng.uniform(t0+G.tpk+.1,t0+len(x)/fs-(G.T-G.tpk)-.1)
        if abs(tp-gps)<8: continue
        s,_=R.m.seg(x,fs,t0,tp,G)
        if np.isfinite(s).all(): return s
def draw(d,rng):
    Mc=d['Mc']*(1+rng.normal(0,.03)); q=rng.uniform(.125,1)**(1/3); c=np.clip(rng.normal(.05,.12,2),-.5,.5); return [Mc,q,c[0],c[1]]
def run(d,k,dt,tag,wave=None):
    fn=f"{H}/data/inj/{tag}_{d['name']}_{k}.npz"
    if os.path.exists(fn): return None
    P=PC.setdefault(d['name'],None) or PC.__setitem__(d['name'],R.prep(d['name'],d['gps'])) or PC[d['name']]
    rng=np.random.default_rng([k,int(d['gps']),7]); p=draw(d,rng); h=np.array(R.wfj(jnp.array(p+[0.,dt]))[0]) if wave is None else wave(p,rng)
    F=rng.uniform(.6,1.4,2); I=np.array([P[i][4] for i in('H1','L1')]); s2=np.array([4/G.T*np.sum(abs(h)**2*I[j])*F[j]**2 for j in(0,1)]); a=(np.sqrt(np.load(f"{H}/data/on/{d['name']}.npz")['r2'].sum(1).mean()) if os.environ.get('SNRMEAS') else d['snr'])/np.sqrt(s2.sum())
    D=np.array([noise(P,i,d['gps'],rng)+h*a*F[j]*np.exp(1j*rng.uniform(0,2*np.pi)-2j*np.pi*G.f*rng.uniform(-.008,.008)) for j,i in enumerate(('H1','L1'))])
    o=R.sample(D,I,[d['Mc'],d['q'],0,0],nb=250,ns=450,tw=.03,seed=k); os.makedirs(H+'/data/inj',exist_ok=True)
    np.savez_compressed(fn,s=o['s'][::8].astype(np.float32),p=p,dt=dt,rhat=o['rhat'],r2=o['r2'].mean(0)); return R.q(o['s'][:,5])
PC={}
if __name__=='__main__':
    grp,n,dt,tag=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),sys.argv[4]; skip=('GW150914','GW231226_101520'); t=time.time(); print('START',sys.argv,time.ctime(),flush=True)
    for k in range(n):
        for d in T:
            if d['group']!=grp or not d['pass'] or d['name'] in skip: continue
            if not all(os.path.exists(f"{H}/data/strain/{d['name']}_{i}.npz") for i in('H1','L1')): print('no data yet',d['name']); continue
            r=run(d,k,dt,tag)
            if r: print(tag,k,d['name'],r,'%.0fs'%(time.time()-t),flush=True)
    print('RESULT done',tag,time.ctime(),flush=True)
