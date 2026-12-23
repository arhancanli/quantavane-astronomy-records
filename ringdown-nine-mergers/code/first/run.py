import model as m, numpy as np, jax, jax.numpy as jnp, time, json, os
G=m.Grid(); WF=m.make(G); ONE=m.make_lnl(G,WF); LO0=np.array([-.8,-.8]); HI0=np.array([2.,2.])
@jax.jit
def wfj(p): return WF(p)
def lnpost(p,D,iS,tw,lo,hi):
    ok=jnp.all((p>lo)&(p<hi)); q=jnp.clip(p,lo,hi); l,r2,tc=ONE(q,D,iS,tw); return jnp.where(ok,l+m.lnprior(q),-jnp.inf),r2,tc
_V=jax.vmap(lnpost,in_axes=(0,None,None,None,None,None))
@jax.jit
def _VB(p,D,iS,tw,lo,hi): return jax.lax.map(lambda q:_V(q,D,iS,tw,lo,hi),p)
def VB(x,D,iS,tw,lo,hi):
    x=np.asarray(x); o=_VB(jnp.array(x.reshape(-1,8,6)),D,iS,tw,jnp.array(lo),jnp.array(hi)); return [np.array(a).reshape((len(x),)+a.shape[2:]) for a in o]
def sample(D,iS,p0,nb=350,ns=850,nw=64,tw=.03,seed=0,fix=False,verbose=False):
    """DE-MC-Z sampler; p0=[Mc,q,c1,c2] rough guess. returns samples, lnp, r2"""
    rng=np.random.default_rng(seed); lo=np.array([p0[0]*.6,.2,-.98,-.98,-.8,-.8]); hi=np.array([p0[0]*1.5,.9999,.98,.98,2.,2.]); D=jnp.array(D); iS=jnp.array(iS); d=6
    def init(n):
        x=np.empty((n,6)); x[:,0]=p0[0]*np.exp(rng.normal(0,.05,n)); x[:,1]=np.clip(rng.normal(p0[1],.12,n),.3,.999); x[:,2:4]=np.clip(rng.normal(0,.15,(n,2)),-.9,.9); x[:,4]=rng.normal(0,.05,n); x[:,5]=np.clip(rng.normal(0,.2,n),-.6,1.5); return x
    x=init(nw); x=np.clip(x,lo+1e-6,hi-1e-6); lp,r2,tc=[np.array(a) for a in VB(x,D,iS,tw,lo,hi)]
    Z=[x.copy()]; A=np.empty((nb+ns,nw,6)); LP=np.empty((nb+ns,nw)); R2=np.empty((nb+ns,nw,D.shape[0])); acc=0
    pool=init(256); pool=np.clip(pool,lo+1e-6,hi-1e-6); arch=np.empty((256+(nb+ns)//5*nw+nw,6)); arch[:256]=pool; na=256
    for k in range(nb+ns):
        if k==60:  # restart the worst walkers from the best ones once
            o=np.argsort(-lp); g=o[:nw//4]; x[o[nw//2:]]=x[rng.choice(g,nw-nw//2)]+rng.normal(0,1e-4,(nw-nw//2,6)); x=np.clip(x,lo+1e-6,hi-1e-6); lp,r2,tc=[np.array(a) for a in VB(x,D,iS,tw,lo,hi)]; arch[:256]=x[rng.integers(0,nw,256)]*(1+rng.normal(0,.01,(256,6)))
        a=arch[rng.integers(0,na,nw)]; b=arch[rng.integers(0,na,nw)]; gam=np.where(rng.random(nw)<.1,1.,2.38/np.sqrt(2*d)*rng.uniform(.5,1.,nw))[:,None]
        mask=rng.random((nw,6))<rng.choice([.34,.67,1.],nw)[:,None]; mask|=(~mask.any(1))[:,None]
        y=x+mask*(gam*np.sqrt(d/np.maximum(mask.sum(1),1))[:,None]*(a-b)+rng.normal(0,1,(nw,6))*np.array([1e-3*p0[0],1e-3,1e-3,1e-3,1e-3,2e-3]))
        l2,rr,_=[np.array(v) for v in VB(y,D,iS,tw,lo,hi)]
        u=np.log(rng.random(nw))<l2-lp; x=np.where(u[:,None],y,x); lp=np.where(u,l2,lp); r2=np.where(u[:,None],rr,r2); A[k]=x; LP[k]=lp; R2[k]=r2; acc+=u.mean()*(k>=nb)
        if k%5==4: arch[na:na+nw]=x; na+=nw
    s=A[nb:]; h=s.shape[0]//2; mu=s.mean(0); W=s.var(0).mean(0); B=mu.var(0); rh=np.sqrt(1+B/W)
    return dict(s=s.reshape(-1,6),lp=LP[nb:].ravel(),r2=R2[nb:].reshape(-1,D.shape[0]),rhat=rh,acc=acc/ns)
def load(name,ifo,gps):
    z=np.load(f'{m.H}/data/strain/{name}_{ifo}.npz'); x=z['x']; return x,int(z['fs']),float(z['t0'])
def prep(name,gps,ifos=('H1','L1')):
    out={}
    for i in ifos:
        x,fs,t0=load(name,i,gps); P,k=m.psd(x,fs,t0,gps,G); iS=np.where((G.f>=m.FMIN)&(G.f<1000),1/P,0); out[i]=(x,fs,t0,P,iS,k)
    return out
def q(a): l,c,u=np.percentile(a,[5,50,95]); return [round(float(c),3),round(float(u-c),3),round(float(c-l),3)]
