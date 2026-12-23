# first program again with a flattened likelihood (power 0.4, weights L^0.6), so that the tails of the posteriors are filled. usage: rd_first_fill.py on | inj TAG k0 k1
import sys,os,time,json; H0=os.path.dirname(os.path.abspath(__file__)); R=os.path.dirname(H0); sys.path.insert(0,H0)
import run as Q,numpy as np,jax,jax.numpy as jnp; m=Q.m; G=Q.G; BE=.4; OUT=R+'/data/filled/'; os.makedirs(OUT,exist_ok=True)
def lnpost(p,D,iS,tw,lo,hi):
    ok=jnp.all((p>lo)&(p<hi)); q=jnp.clip(p,lo,hi); l,r2,tc=Q.ONE(q,D,iS,tw); return jnp.where(ok,BE*l+m.lnprior(q),-jnp.inf),r2,tc
_V=jax.vmap(lnpost,in_axes=(0,None,None,None,None,None))
@jax.jit
def _VB(p,D,iS,tw,lo,hi): return jax.lax.map(lambda q:_V(q,D,iS,tw,lo,hi),p)
def VB(x,D,iS,tw,lo,hi): x=np.asarray(x); o=_VB(jnp.array(x.reshape(-1,8,6)),D,iS,tw,jnp.array(lo),jnp.array(hi)); return [np.array(a).reshape((len(x),)+a.shape[2:]) for a in o]
Q.VB=VB; lpr=lambda s: np.log(s[:,0])+.4*np.log1p(s[:,1])-1.2*np.log(s[:,1])+sum(np.log(-np.log(np.maximum(abs(s[:,k]),1e-6)/m.AMAX)) for k in (2,3))
def go(fn,D,I,p0,nb,ns,tw,seed,lab,ref):
    if os.path.exists(fn): return
    t=time.time(); o=Q.sample(np.array(D),np.array(I),p0,nb=nb,ns=ns,tw=tw,seed=seed); s=o['s'][::5]; l=(o['lp'][::5]-lpr(s))/BE; w=np.exp((1-BE)*(l-l.max())); np.savez_compressed(fn,s=np.c_[s[:,4:6],w].astype(np.float32))
    c=lambda x,w: np.interp([.05,.5,.95],np.cumsum(w[np.argsort(x)])/w.sum(),np.sort(x)).round(3); r=np.load(ref)['s'][:,5]; print(lab,'effective %.0f'%(w.sum()**2/(w**2).sum()),'dtau',c(s[:,5],w),'plain',np.quantile(r,[.05,.5,.95]).round(3),'rhat %.2f'%o['rhat'].max(),'%.0f s'%(time.time()-t),flush=True)
T={d['name']:d for d in json.load(open(R+'/data/targets.json'))}; N9=[d['name'] for d in T.values() if d['group']=='o4c' and d['pass']]; print('START',sys.argv,time.ctime(),flush=True)
if sys.argv[1]=='on':
    for n in N9:
        d=T[n]; P=Q.prep(n,d['gps']); D=[];I=[]
        for i in ('H1','L1'): x,fs,t0,S,iS,k=P[i]; s,tp=m.seg(x,fs,t0,d['gps'],G); D.append(s); I.append(iS)
        go(f'{OUT}on_{n}.npz',D,I,[d['Mc'],d['q'],0,0],300,1000,.12,11,n,f'{R}/data/on/{n}.npz')
else:
    import inject as J; tag,k0,k1=sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); PC={}
    for k in range(k0,k1):
        for n in N9:
            fn=f'{OUT}{tag}_{n}_{k}.npz'
            if os.path.exists(fn): continue
            d=T[n]
            if n not in PC: PC[n]=Q.prep(n,d['gps'])
            P=PC[n]; rng=np.random.default_rng([k,int(d['gps']),7]); p=J.draw(d,rng); h=np.array(Q.wfj(jnp.array(p+[0.,0.]))[0]); F=rng.uniform(.6,1.4,2); I=np.array([P[i][4] for i in('H1','L1')]); s2=np.array([4/G.T*np.sum(abs(h)**2*I[j])*F[j]**2 for j in(0,1)])
            a=(np.sqrt(np.load(f"{R}/data/on/{n}.npz")['r2'].sum(1).mean()) if tag=='grm' else d['snr'])/np.sqrt(s2.sum()); D=np.array([J.noise(P,i,d['gps'],rng)+h*a*F[j]*np.exp(1j*rng.uniform(0,2*np.pi)-2j*np.pi*G.f*rng.uniform(-.008,.008)) for j,i in enumerate(('H1','L1'))])
            f0=f'{R}/data/inj/{tag}_{n}_{k}.npz'; assert np.allclose(np.load(f0)['p'],p); go(fn,D,I,[d['Mc'],d['q'],0,0],250,700,.03,k,f'{tag} {n} {k}',f0)
print('RESULT done',time.ctime(),flush=True)
