# RULE2 C and D: same prior and likelihood as np_test.py, drawing by adaptive importance sampling around the best fit
import sys; sys.path.insert(0,'code')
import numpy as np, csv, json, collections; from np_orb import *
from scipy.optimize import least_squares
from scipy.stats import chi2 as X2, multivariate_t as MT
def prior(r):
    o=order(r); v=np.array([F(r.get(p,'')) for p in KEY]); v[3]=0 if np.isnan(v[3]) else v[3]; v[4]=0 if np.isnan(v[4]) else v[4]
    c=[F(x) for x in r['correlations'].strip('()[]{} ').replace('"','').split(',')]; m=len(o); C=np.eye(m); iu=[(i,j) for j in range(1,m) for i in range(j)]; assert len(iu)==len(c)
    for (i,j),x in zip(iu,c): C[i,j]=C[j,i]=x
    s=np.array([F(r.get(p+'_error','')) for p in o]); s[~np.isfinite(s)]=0; S=C*np.outer(s,s); q=[k for k,p in enumerate(KEY) if p in o]; ix=[o.index(KEY[k]) for k in q]
    w,U=np.linalg.eigh(S[np.ix_(ix,ix)]); A=np.zeros((len(q),7)); A[:,q]=(U*np.sqrt(np.maximum(w,0))).T; sc=np.array([1,1,np.pi/180,1,np.pi/180,1,1]); return v*sc,A*sc
def par(y,v,A): return v+y@A
def good(X,v): return (X[...,5]>.3*v[5])&(X[...,5]<3*v[5])&(X[...,1]>0)&(X[...,0]>0)&(X[...,3]<.985)
def curves(X,t):
    X=np.atleast_2d(X); return curve(t[None,:],*[np.where(good(X,X[0]) if False else True,X[:,k],X[:,k])[:,None] for k in range(7)])[0]
class Post:
    def __init__(s,r,t,V,sg): s.v,s.A=prior(r); s.t,s.V,s.sg=t,V,sg; s.w=1/sg**2; s.d=len(s.A)
    def m(s,Y):
        X=par(Y,s.v,s.A); X=np.atleast_2d(X).copy(); ok=good(X,s.v); X[:,5]=np.clip(X[:,5],.05*s.v[5],None); X[:,1]=np.where(X[:,1]>0,X[:,1],s.v[1]); M=curves(X,s.t); return M,ok
    def chi(s,Y,f):
        M,ok=s.m(Y); f=np.asarray(f); D=s.V-(f[:,None]*M if f.ndim else f*M); g=(D@s.w)/s.w.sum(); return ((D-g[:,None])**2)@s.w,ok
    def lp(s,Z,f=None):
        Y=Z[:,:s.d]; ff=f if f is not None else Z[:,s.d]; c,ok=s.chi(Y,ff); l=-.5*c-.5*(Y**2).sum(1); ok=ok&((ff>=-.0)&(ff<=8) if f is None else True); return np.where(ok,l,-1e300)
    def fit(s,f,sgn,starts):
        def R(z):
            y=z[:s.d]; ff=f if f is not None else z[s.d]*sgn; M,_=s.m(y[None]); D=s.V-ff*M[0]; g=(D@s.w)/s.w.sum(); return np.r_[(D-g)/s.sg,y]
        out=[]
        for y0 in starts:
            z0=np.r_[y0,[] if f is not None else [1.]]; u=least_squares(R,z0,max_nfev=400); C=np.linalg.pinv(u.jac.T@u.jac+1e-9*np.eye(len(z0))); out.append((u.cost,u.x,C))
        out.sort(key=lambda a:a[0]); keep=[out[0]]
        for a in out[1:]:
            if a[0]<out[0][0]+8 and all(np.abs(a[1]-b[1]).max()>.3 for b in keep): keep.append(a)
        return keep[:4]
    def run(s,f,sgn,starts,rng,n=6000,it=8):
        md=s.fit(f,sgn,starts); mu=[m[1] for m in md]; C=[m[2]*1.3 for m in md]; best=None
        def lpf(Z): return s.lp(Z,f*1.0 if f is not None else None) if f is not None else s.lps(Z,sgn)
        for k in range(it):
            T=[MT(mu[i],C[i],df=6,allow_singular=True,seed=rng) for i in range(len(mu))]; nn=n if k<it-1 else 4*n; Z=np.concatenate([np.atleast_2d(q.rvs(nn//len(T))) for q in T]); lq=np.logaddexp.reduce([q.logpdf(Z) for q in T],axis=0)-np.log(len(T)); lw=lpf(Z)-lq; W=np.exp(lw-lw.max()); ess=W.sum()**2/(W**2).sum(); lz=np.log(W.mean())+lw.max()
            if best is None or ess/len(W)>best[2]/len(best[1]) or k==it-1 and ess>best[2]: best=(Z,W/W.sum(),ess,lz)
            if ess>.25*nn and k>0 and ess>1500: break
            mm=(W[:,None]*Z).sum(0)/W.sum(); CC=((Z-mm)*(W/W.sum())[:,None]).T@(Z-mm)
            if ess>30: mu=[mm]+[m[1] for m in md[:2]]; C=[CC*1.5+1e-12*np.eye(len(mm))]+[m[2]*1.5 for m in md[:2]]
            else: C=[c*1.6 for c in C]
        return best
    def lps(s,Z,sgn):
        Y=Z[:,:s.d]; f=Z[:,s.d]; c,ok=s.chi(Y,f*sgn); return np.where(ok&(f>=0)&(f<=8),-.5*c-.5*(Y**2).sum(1),-1e300)
def m2dark(a1,P,M1):
    y=a1**3/(P/365.25)**2; m=np.full_like(a1,.05)
    for _ in range(80): m=(y*(M1+m)**2)**(1/3)
    return m*1047.57
def wq(x,w,p): i=np.argsort(x); c=np.cumsum(w[i]); return np.interp(np.asarray(p)/100,c/c[-1],x[i])
def load():
    vis=collections.defaultdict(list)
    for a,b in zip(csv.DictReader(open('data/visits_blind.csv')),csv.DictReader(open('data/visits_rv.csv'))):
        assert a['ap']==b['ap'] and a['jd']==b['jd']; a['rv']=b['rv']; vis[a['ap']].append(a)
    el={(r['source_id'],r['solution_type']):r for g in('main','supp') for r in csv.DictReader(open(f'data/el_{g}.csv'))}; T=json.load(open('data/test_A.json')); by=collections.defaultdict(list)
    for t in T: by[t['sid']].append(t)
    return vis,el,{s:max(v,key=lambda t:t['sig']) for s,v in by.items()}
def visits(vis,ap):
    v=[q for q in vis[ap] if 0<F(q['e'])<2 and F(q['jd'])>2455000 and np.isfinite(F(q['rv']))]; return v,np.array([F(q['jd']) for q in v]),sig_apogee([F(q['e']) for q in v]),np.array([F(q['rv']) for q in v])
if __name__=='__main__':
    vis,el,B=load(); ids=json.load(open('data/ids16.json')); rest=[s for s in json.load(open('data/ids55.json')) if s not in ids]; out={}
    for s in ids+rest:
        t=B[s]; r=el[(s,t['st'])]; v,jd,sg,V=visits(vis,t['ap']); res=[]
        for seed in ((1,2) if s in ids else (1,)):
            rng=np.random.default_rng(seed); p=Post(r,jd,V,sg); Y0=np.vstack([np.zeros((1,p.d)),rng.normal(size=(8000,p.d))]); sgn=1 if t['s']==0 else -1; c,ok=p.chi(Y0,float(sgn)); o=np.argsort(c+(Y0**2).sum(1)+1e9*~ok)[:4]; st=[np.zeros(p.d)]+[Y0[i] for i in o]
            a=p.run(float(sgn),sgn,st,rng); a2=p.run(float(-sgn),-sgn,st[:3],rng,2000,4); j=p.run(None,sgn,st,rng); tw=max(p.run(float(sgn*f),sgn,st[:3],rng,2000,4)[3] for f in(.4,.5,.6,.7)); D=V-(V@p.w)/p.w.sum(); l0=-.5*(D*D)@p.w
            l0-=0; norm=.5*p.d*np.log(2*np.pi)   # the prior is a unit normal; lp leaves out its constant
            la,lb,lt=a[3]-norm,a2[3]-norm,tw-norm; f=j[0][:,p.d]; fh=(j[1]*f).sum(); sf=np.sqrt((j[1]*(f-fh)**2).sum()); lg=t['logg']; M1=t['M1']; Me=max(t['M1e'],(.2 if lg<3.5 else .1)*M1); X=par(a[0][:,:p.d],p.v,p.A); M1d=np.maximum(rng.normal(M1,Me,len(X)),.05); m2=m2dark(np.maximum(X[:,0]/np.maximum(X[:,1],1e-9),1e-9),np.maximum(X[:,5],.05),M1d); q=wq(m2,a[1],[2.3,15.9,50,84.1,97.7]); c1=p.chi(a[0],float(sgn))[0]; pm=X2.sf(c1[a[1]>0].min(),max(len(V)-1,1)); el5=(a[1][:,None]*X).sum(0)
            res.append(dict(ess=a[2],essf=j[2],l1=la-l0,lopp=la-lb,ltwin=la-lt,f=fh,sf=sf,p1=pm,m=list(q),M1=M1,Me=Me,logg=lg,P=el5[5],e=el5[3]))
        out[s]=dict(res=res,ap=t['ap'],n=len(V),st=t['st'],sgn=sgn); z=res[0]; line=z['l1']>=8 and abs(z['f']-1)<=2*z['sf'] and z['sf']<=.25 and z['p1']>1e-3
        print(s,'ess',[f"{x['ess']:.0f}/{x['essf']:.0f}" for x in res],f"l1 {z['l1']:.0f} opp {z['lopp']:.0f} tw {z['ltwin']:.1f} f {z['f']:.2f}+-{z['sf']:.2f} p {z['p1']:.1e}",'M',' | '.join(' '.join(f"{y:.0f}" for y in x['m']) for x in res),'LINE' if line else 'FAILS LINE',flush=True); json.dump(out,open('data/samp_A.json','w'))
    print('RESULT samp',len(out))
