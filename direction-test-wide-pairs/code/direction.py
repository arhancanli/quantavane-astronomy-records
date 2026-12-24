"""The direction test: does the relative motion of wide pairs depend on the direction of the Milky Way's pull as QUMOND predicts?
Estimator and channel definitions as frozen before the result was opened; the template tables come from simulate.py."""
import os,sys,glob,gzip,json,numpy as np
H=os.path.dirname(os.path.abspath(__file__));O=os.path.join(H,'..','out')
A0=1.2e-10;GMs=1.32712e20;AU=1.495979e11
UB=np.geomspace(.1,14,16);UC=np.sqrt(UB[1:]*UB[:-1]);XB=np.linspace(-3.5,1.2,48);LV=np.linspace(-3.5,1.2,95);xc=.5*(LV[1:]+LV[:-1])
EU=[.5,.7,1,1.4,2,3,4.5,30];EN=[0,.06,.12,.2,.3,.4];ex,ey,ez=np.eye(3)
EP=np.array([0.0963,-0.8623,0.4971])                                                        # ecliptic pole, Galactic axes (replaced below by the exact value)
RG=np.array([[-0.0548755604,-0.8734370902,-0.4838350155],[0.4941094279,-0.4448296300,0.7469822445],[-0.8676661490,-0.1980763734,0.4559837762]])
EP=RG@np.array([0,-np.sin(np.deg2rad(23.4393)),np.cos(np.deg2rad(23.4393))])
# ---- pairs
def field_dir(k,D):
    """unit vector of the Milky Way's pull at the pair (Galactic axes): circular speed 233 km/s, centre at 8178 pc, thin and thick disc for the vertical part"""
    pos=k*D[:,None];X=8178-pos[:,0];Y=-pos[:,1];R=np.hypot(X,Y);z=pos[:,2]+20;az=abs(z);S=13*np.tanh(az/100)+33*(1-np.exp(-az/300))+.02*az
    g=np.stack([233.**2/R*X/R,233.**2/R*Y/R,-np.sign(z)*2*np.pi*4.30091e-3*S],-1);return g/np.linalg.norm(g,axis=1)[:,None]
def axes(l,b):
    l,b=np.deg2rad(l),np.deg2rad(b);k=np.stack([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)],-1);return k,np.stack([-np.sin(l),np.cos(l),0*l],-1),np.stack([-np.sin(b)*np.cos(l),-np.sin(b)*np.sin(l),np.cos(b)],-1)
def read(sample,seed=None,binaries=False):
    """pairs.csv.gz -> arrays.  sample = wide | control (new close pairs, 0.12<u<0.42) | close (200-1000 AU) | neighbour (wide pairs with another star within 4 arcseconds).
    Pairs in which a star has an orbit, an acceleration or a velocity trend in Gaia DR4 (column dr4_binary) are left out; binaries=True keeps them, which is the sample of version 1.
    seed=None: the values of the frozen analysis.  seed=integer: a new random draw of the noise that makes the error ellipse round, then the same cuts."""
    c=dict(wide='0',control='1',close='2',neighbour='3')[sample];f=lambda x:float(x) if x.strip() else np.nan
    with gzip.open(os.path.join(H,'..','data','pairs.csv.gz'),'rt') as h: next(h);a=np.array([[f(x) for x in r.split(',')[3:]] for r in h if r[0]==c])
    l,b,D,s,M,u,ps,v1,v2,c1,c2,c3,rv,R,fz,vt,et,pv,bi=a.T;k,el,eb=axes(l,b);d=lambda p:np.sin(np.deg2rad(p))[:,None]*el+np.cos(np.deg2rad(p))[:,None]*eb;n=d(ps);vN=29.785*np.sqrt(M/s)
    if seed is None: w=d(np.nan_to_num(pv));ok=fz==1
    else:
        g=np.random.default_rng(seed).normal(size=len(l));q=.5*(c1+c2);h=np.hypot(.5*(c1-c2),c3);t=.5*np.arctan2(c3,.5*(c1-c2))+np.pi/2;x=v1+g*np.sqrt(2*h)*np.cos(t);y=v2+g*np.sqrt(2*h)*np.sin(t)       # noise along the short axis
        v=np.hypot(x,y);w=(x/v)[:,None]*n+(y/v)[:,None]*np.cross(k,n);vt=v/vN;et=np.sqrt(q+h+rv**2/2)/vN;ok=(et<.4)&(vt>.05)&(vt<2)
    if not binaries: ok=ok&(bi==0)
    P=dict(k=k,D=D,s=s,M=M,u=u,vt=vt,et=et,n=n,w=w,R=R,g=field_dir(k,D),row=np.arange(len(l)),vpar=v1,vperp=v2,C1=c1,C2=c2,C3=c3,rv=rv);return {q:P[q][ok] for q in P}
def sub(P,m): return {c:P[c][m] for c in P}
# ---- template functions from the simulated tables
def tables(nm,key,only=None):
    f=sorted(glob.glob(os.path.join(O,f'sim_{nm}_[0-9]*.npz')));return [np.load(a)[key].astype('f8') for a in f][:only]
def newton_sym(J):                                                                          # Newton: only psi = chi - phi matters, and not its sign
    G=np.zeros((15,1,12,47))
    for f in range(6): G[:,0]+=np.roll(J[:,:,f].sum(1),-f,axis=1)
    G=.5*(G+np.roll(G[:,:,::-1],1,axis=2));K=np.stack([np.roll(G[:,0],f,axis=1) for f in range(6)],1);return np.repeat(K[:,None],5,1)
def dcoef(Hh):
    """speed: slope of the efficient score of ln v with sin^2(beta) cos^2(phi)"""
    d=xc[1]-xc[0];k=np.exp(-.5*(np.arange(-8,9)*d/.08)**2);k/=k.sum();SB=(np.arange(5)+.5)/5;PH=(np.arange(8)+.5)/8*np.pi/2;o=[]
    for i in range(15):
        h=Hh[i];p=h.sum((0,1));p=np.convolve(p/p.sum(),k,'same')+1e-5;psi=np.clip(-np.gradient(np.log(p),xc),-8,8);psi-=(psi*p).sum()/p.sum();I=(psi*np.gradient(-p,xc)).sum()/p.sum();y=psi/I
        q=SB[:,None]*np.cos(PH)[None]**2;n=h.sum(2);m=(h*y).sum(2)/np.maximum(n,1e-9);a=b=0
        for j in range(5): w=n[j];t=q[j]-np.average(q[j],weights=w);a+=(w*t*m[j]).sum();b+=(w*t*t).sum()
        o.append(a/b)
    return np.array(o)
def ecoef(J):
    """velocity direction: slope of <cos 2chi - c cos 2phi> with sin^2(beta), through zero"""
    f=(np.arange(6)+.5)/6*np.pi/2;h=(np.arange(12)+.5)/12*np.pi;sb=(np.arange(5)+.5)/5;W=J.sum(4);o=[]
    for i in range(15):
        c=(W[i]*np.cos(2*(h[None]-f[:,None]))).sum()/W[i].sum();y=np.cos(2*h)[None]-c*np.cos(2*f)[:,None];n=W[i].sum((1,2));mm=(W[i]*y).sum((1,2))/n;o.append((n*sb*mm).sum()/(n*sb*sb).sum())
    return np.array(o)
class Template:
    def __init__(s,d,e):
        lu=np.log(UC);q=lu>-1.2;W=np.vander(lu,4)[q];s.raw=(d,e);s.cd=np.linalg.lstsq(W,d[q],rcond=None)[0];s.ce=np.linalg.lstsq(W,e[q],rcond=None)[0]
    def _f(s,c,u): lu=np.log(np.clip(u,.45,14));return np.where(lu<np.log(.6),0,np.vander(lu,4)@c)
    def d(s,u): return np.clip(s._f(s.cd,u),0,None)
    def e(s,u): return s._f(s.ce,u)
def template(nm='main'):
    if nm=='old': z=np.load(os.path.join(O,'template_old.npz'));return Template(z['d'],z['e'])                # the first version, with the energy error
    return Template(dcoef(sum(tables(nm,'h'))),ecoef(sum(tables(nm,'j'))))
# ---- estimator
def psi_of(x,ub):
    y=np.zeros_like(x);I=np.zeros_like(x);g=np.linspace(np.log(.05)-.4,np.log(2)+.4,240);dg=g[1]-g[0]
    for b in np.unique(ub):
        m=ub==b;h=np.histogram(x[m],np.append(g-dg/2,g[-1]+dg/2))[0].astype(float);bw=max(.07,.9*x[m].std()*m.sum()**-.2)
        K=np.exp(-.5*(np.arange(-60,61)*dg/bw)**2);K/=K.sum();p=np.convolve(h,K,'same');p/=p.sum();p+=1e-5;ps=np.clip(-np.gradient(np.log(p),g),-6,6)
        q=np.interp(x[m],g,ps);y[m]=q-q.mean();I[m]=(ps*-np.gradient(p,g)).sum()/p.sum()
    return y,I
def tens(p,q,N): p=np.broadcast_to(p,(N,3));q=np.broadcast_to(q,(N,3));t=np.einsum('ni,nj->nij',p,q);return .5*(t+t.transpose(0,2,1))
def frame(P): g=P['g'];k=P['k'];e1=g-(g*k).sum(1)[:,None]*k;e1/=np.linalg.norm(e1,axis=1)[:,None];return e1,np.cross(k,e1)
def prep(P,T,const=None):
    N=len(P['u']);x=np.log(P['vt']);iu=np.digitize(P['u'],EU) if const is None else 0;ub=iu*10+np.digitize(P['et'],EN);y,I=psi_of(x,ub)
    e1,e2=frame(P);ph=np.arctan2((P['n']*e2).sum(1),(P['n']*e1).sum(1));ch=np.arctan2((P['w']*e2).sum(1),(P['w']*e1).sum(1));psi=ch-ph;c=np.zeros(N)
    for b in np.unique(ub): q=ub==b;c[q]=np.cos(2*psi[q]).mean()
    d,e=(T.d(P['u']),T.e(P['u'])) if const is None else (np.full(N,const[0]),np.full(N,const[1]))
    return dict(N=N,y=y,I=np.maximum(I,1e-3),ph=ph,psi=psi,c=c,d=d,e=e,e1=e1,e2=e2,k=P['k'],g=P['g'])
def TQ(Z,Q): f=lambda a,b:np.einsum('ni,nij,nj->n',a,Q,b);return f(Z['e1'],Z['e1'])-f(Z['e2'],Z['e2']),2*f(Z['e1'],Z['e2'])
def axis(P,which):
    N=len(P['u']);return dict(true=lambda:tens(P['g'],P['g'],N),xy=lambda:tens(ex,ey,N),xz=lambda:tens(ex,ez,N),yz=lambda:tens(ey,ez,N),ecl=lambda:tens(EP,EP,N),pole=lambda:tens(ez,ez,N))[which]()
def est(Z,TT,al=0.):
    """amplitudes for each axis in TT: speed channel, then velocity-direction channel"""
    ph=Z['ph']+al;ch=ph+Z['psi'];cp,sp=np.cos(2*ph),np.sin(2*ph);X=np.stack([Z['d']*.5*(a*cp+b*sp) for a,b in TT],1);A1=np.linalg.solve((X*Z['I'][:,None]).T@X,X.T@Z['y'])
    Yc=np.cos(2*ch)-Z['c']*cp;Ys=np.sin(2*ch)-Z['c']*sp;U=np.stack([Z['e']*a for a,b in TT],1);V=np.stack([Z['e']*b for a,b in TT],1);A2=np.linalg.solve(U.T@U+V.T@V,U.T@Yc+V.T@Ys);return np.concatenate([A1,A2])
def both(P,T,ns=0,seed=3,which='true',const=None):
    """-> dict(nopole=[speed,direction], pole=[speed,direction,pole term speed,pole term direction]) and the same quantities for ns skies in which each pair is turned by a random angle"""
    Z=prep(P,T,const);T1=TQ(Z,axis(P,which));T2=TQ(Z,axis(P,'pole'));f=lambda al:np.concatenate([est(Z,[T1],al),est(Z,[T1,T2],al)[[0,2,1,3]]]);A=f(0.);rng=np.random.default_rng(seed)
    return A,np.array([f(rng.random(Z['N'])*2*np.pi) for _ in range(ns)])
NM=('speed, no pole term','direction, no pole term','speed, pole term free','direction, pole term free','pole term in speed','pole term in direction')
def comb(a,s): a,s=np.asarray(a,float),np.asarray(s,float);w=s**-2;return (a*w).sum()/w.sum(),w.sum()**-.5
# ---- artificial skies on the real geometry
def mocksky(P,J,rng,fh,fc,kick=(.05,2.)):
    N=len(P['u']);ui=np.clip(np.digitize(P['u'],UB)-1,0,14);sb=1-((P['k']*P['g']).sum(1))**2;bi=np.clip((sb*5).astype(int),0,4);x=np.empty(N);ph=np.empty(N);ch=np.empty(N)
    for i in range(15):
        for b in range(5):
            q=np.where((ui==i)&(bi==b))[0]
            if len(q)==0: continue
            h=J[i,b].ravel();c=np.cumsum(h);j=np.minimum(np.searchsorted(c/c[-1],rng.random(len(q))),len(h)-1);p,j=np.divmod(j,12*47);w,l=np.divmod(j,47)
            x[q]=XB[l]+rng.random(len(q))*.1;ph[q]=(p+rng.random(len(q)))/6*np.pi/2;ch[q]=(w+rng.random(len(q)))/12*np.pi
    sg=np.where(rng.random(N)<.5,-1,1);ph*=sg;ch*=sg;vN=29.785*np.sqrt(P['M']/P['s']);v=(np.exp(x+rng.normal(size=N)*.06))[:,None]*np.stack([np.cos(ch),np.sin(ch)],1)
    v+=rng.normal(size=(N,2))*P['et'][:,None];hid=rng.random(N)<fh;kk=np.exp(rng.uniform(np.log(kick[0]),np.log(kick[1]),N))/vN;v+=rng.normal(size=(N,2))*(kk*hid)[:,None]
    c=rng.random(N)<fc;r=2*np.sqrt(rng.random(N));t=rng.random(N)*2*np.pi;v[c]=np.stack([r*np.cos(t),r*np.sin(t)],1)[c];ph[c]=rng.random(c.sum())*2*np.pi
    e1,e2=frame(P);Q=dict(P);Q['vt']=np.hypot(*v.T);a=np.arctan2(v[:,1],v[:,0]);Q['n']=np.cos(ph)[:,None]*e1+np.sin(ph)[:,None]*e2;Q['w']=np.cos(a)[:,None]*e1+np.sin(a)[:,None]*e2
    return sub(Q,(Q['vt']>.05)&(Q['vt']<2))
def jtable(nm): return newton_sym(sum(tables('newton','j'))) if nm=='newton' else sum(tables(nm,'j'))
