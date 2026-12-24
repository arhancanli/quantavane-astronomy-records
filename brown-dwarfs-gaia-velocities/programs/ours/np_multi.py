# RULE4 engine, program one: Gaia orbit against velocities of several instruments, one free offset each
import sys; sys.path.insert(0,'code'); from np_samp import *
import pickle
FL={'S':.05,'C':.05,'N':.05,'E':.08,'H1':.01,'H2':.01,'K':.01,'A':0.}
def ep15(t,gap=15):
    o=np.argsort(t); g=np.zeros(len(t),int); k=0
    for a,b in zip(o[:-1],o[1:]): k+=t[b]-t[a]>gap; g[b]=k
    return g
def soub():
    H=None; d=collections.defaultdict(list)
    for l in open('data/rv/soub_rvstdmes.tsv'):
        if l[0]=='#' or not l.strip(): continue
        a=[x.strip() for x in l.rstrip('\n').split('\t')]
        if H is None: H=a; continue
        if a[0].isdigit(): d[a[1]].append((2400000.5+F(a[3]),F(a[4]),F(a[5]),a[2]))
    return d
def gather(o,so,ST):
    "nightly means per instrument: list of (jd, km/s, err, instrument); ESO list before RVBank, HARPS rows of Soubiran only if neither exists"
    names=o['m']; R=[]; harps=[m for m in names if m[0]=='ESO'] or [m for m in names if m[0]=='RVB']
    if harps:
        m=max(harps,key=lambda m:len(ST[(m[0],m[1])])); a=ST[(m[0],m[1])]
        for x in a:
            if np.isfinite(x[:3]).all() and 0<x[2]<200: R.append((x[0],x[1]/1000,x[2]/1000,'H1' if x[0]<2457175 else 'H2'))
    for m in names:
        if m[0]=='HIR': R+=[(x[0],x[1]/1000,x[2]/1000,'K') for x in ST[('HIR',m[1])] if np.isfinite(x[:3]).all()]
        if m[0]=='SOU': R+=[(t,v,e,i) for t,v,e,i in so[m[1]] if np.isfinite([t,v,e]).all() and not (i=='H' and harps)]
    R=[(t,v,e,'H1' if i=='H' and t<2457175 else 'H2' if i=='H' else i) for t,v,e,i in R]; B=collections.defaultdict(list)
    for t,v,e,i in R: B[(i,int(np.floor(t)))].append((t,v,e))
    out=[]
    for (i,n),x in sorted(B.items(),key=lambda z:z[0][1]):
        x=np.array(x); med=np.median(x[:,1]); out.append((x[:,0].mean(),med,np.hypot(max(np.median(x[:,2])/np.sqrt(len(x)),1e-4),FL.get(i,.05)),i))
    keep=[]
    for i in {x[3] for x in out}:
        y=[x for x in out if x[3]==i]; g=ep15(np.array([x[0] for x in y]))
        if g.max()>=1: keep+=y
    return keep
class PM(Post):
    def __init__(s,r,t,V,sg,inst):
        super().__init__(r,t,V,sg); s.I=[np.array([x==i for x in inst]) for i in sorted(set(inst))]
    def res(s,D):
        D=D.copy()
        for k in s.I: D[...,k]-=((D[...,k]@s.w[k])/s.w[k].sum())[...,None]
        return D
    def chi(s,Y,f):
        M,ok=s.m(Y); f=np.asarray(f); return (s.res(s.V-(f[:,None]*M if f.ndim else f*M))**2)@s.w,ok
    def fit(s,f,sgn,starts):
        def R(z):
            y=z[:s.d]; ff=f if f is not None else z[s.d]*sgn; M,_=s.m(y[None]); return np.r_[s.res(s.V-ff*M[0])/s.sg,y]
        out=[]
        for y0 in starts:
            z0=np.r_[y0,[] if f is not None else [1.]]; u=least_squares(R,z0,max_nfev=300); out.append((u.cost,u.x,np.linalg.pinv(u.jac.T@u.jac+1e-9*np.eye(len(z0)))))
        out.sort(key=lambda a:a[0]); keep=[out[0]]
        for a in out[1:]:
            if a[0]<out[0][0]+8 and all(np.abs(a[1]-b[1]).max()>.3 for b in keep): keep.append(a)
        return keep[:4]
def forecast(r,t,sg,inst):
    p=PM(r,t,np.zeros(len(t)),sg,inst); rng=np.random.default_rng(1); M,ok=p.m(np.vstack([np.zeros((1,p.d)),rng.normal(size=(400,p.d))])); d=(M-M[0])[ok]; C=(d.T@d)/len(d)+np.diag(sg**2); A=np.array([k*1. for k in p.I]).T; W=np.linalg.inv(C); m=M[0]; N=A.T@W@A; b=A.T@W@m; return np.sqrt(max(m@W@m-b@np.linalg.solve(N,b),0))
def test(r,t,V,sg,inst,M1,Me,seed=1,n=5000):
    rng=np.random.default_rng(seed); p=PM(r,t,V,sg,inst); Y0=np.vstack([np.zeros((1,p.d)),rng.normal(size=(6000,p.d))]); nm=.5*p.d*np.log(2*np.pi); L={}
    for s in(1,-1): c,ok=p.chi(Y0,float(s)); o=np.argsort(c+(Y0**2).sum(1)+1e9*~ok)[:3]; L[s]=(p.run(float(s),s,[np.zeros(p.d)]+[Y0[i] for i in o],rng,n),[np.zeros(p.d)]+[Y0[i] for i in o])
    s=max(L,key=lambda k:L[k][0][3]); a,st=L[s]; j=p.run(None,s,st,rng,n); D=p.res(V); l0=-.5*(D*D)@p.w; f=j[0][:,p.d]; fh=(j[1]*f).sum(); sf=np.sqrt((j[1]*(f-fh)**2).sum()); c1=p.chi(a[0],float(s))[0]; dof=max(len(V)-len(p.I),1); X=par(a[0][:,:p.d],p.v,p.A)
    m2=m2dark(np.maximum(X[:,0]/np.maximum(X[:,1],1e-9),1e-9),np.maximum(X[:,5],.05),np.maximum(rng.normal(M1,Me,len(X)),.05)); q=wq(m2,a[1],[2.3,15.9,50,84.1,97.7]); el5=(a[1][:,None]*X).sum(0); sP=np.sqrt((a[1]*(X[:,5]-el5[5])**2).sum())
    cb=(j[1]>0); free=p.chi(j[0][cb][:,:p.d],j[0][cb][:,p.d]*s)[0].min(); return dict(gain=a[3]-nm-l0,opp=a[3]-L[-s][0][3],f=fh,sf=sf,chi1=float(c1[a[1]>0].min()),dof=dof,p1=float(X2.sf(c1[a[1]>0].min(),dof)),pfree=float(X2.sf(free,max(dof-1,1))),m=list(q),P=el5[5],sP=sP,e=el5[3],sgn=s,ess=a[2],essf=j[2],chi0=float((D*D)@p.w))
