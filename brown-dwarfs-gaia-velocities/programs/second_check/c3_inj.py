# false contradiction rate of the FROZEN rule (lane's own like/verdict, copied word for word apart from a coarser f grid and float32): a true dark companion, orbit drawn from Gaia's covariance, on this star's own visits
import sys,time; sys.path.insert(0,'.')
from c3_lib import *
FG=np.round(np.arange(-8,8.001,.05),2).astype(np.float32); i1=[int(np.argmin(abs(FG-s))) for s in(1,-1)]; i0=int(np.argmin(abs(FG)))
def like(M,V,sg):
    w=1/sg**2; W=w.sum(); m=M-(M@w)[:,None]/W; v=V-(V@w)/W; a=(m*m)@w; b=m@(v*w); c=(v*v)@w
    q=(c-2*np.outer(b,FG)+np.outer(a,FG**2)); mn=q.min(); L=np.log(np.mean(np.exp(-.5*(q-mn)),0)+1e-300)-.5*mn
    return L,c,np.min(np.where(a>0,c-b*b/np.maximum(a,1e-12),c)),q
def verdict(M,V,sg):
    L,c0,cb,q=like(M,V,sg); s=0 if L[i1[0]]>=L[i1[1]] else 1; p=np.exp(L-L.max()); h=FG>=0 if s==0 else FG<=0; ph=np.where(h,p,0); ph/=ph.sum(); fh=abs((ph*FG).sum()); sf=np.sqrt(max((ph*FG**2).sum()-fh**2,0))
    l1=L[i1[s]]-L[i0]; tw=(abs(FG)>=.4)&(abs(FG)<=.7)&h; lt=L[i1[s]]-L[tw].max(); n=len(V); p1=X2.sf(q[:,i1[s]].min(),max(n-1,1)); pb=X2.sf(cb,max(n-2,1)); ltw=L[tw].max()
    if l1>=8 and abs(fh-1)<=2*sf and sf<=.25 and lt>=3 and p1>1e-3: return 'pass'
    if pb<1e-4: return 'wrong curve'
    if l1<=-5 and fh+2*sf<.5: return 'no motion'
    if fh-1>3*sf and fh>1.3: return 'heavier'
    if .3<=fh<=.75 and L[i1[s]]<ltw-5 and L[i0]<ltw-5: return 'twin'
    return 'undecided'
vis,el,R,T=load(); FN='inj.json'; out=json.load(open(FN)) if os.path.exists(FN) else {}; t0=time.time(); NI=int(sys.argv[2])
for r in R:
    k=r['set']+r['gaia_dr4']
    if k in out or time.time()-t0>float(sys.argv[1]): continue
    t=T[(r['set'],r['gaia_dr4'])]; v,jd,e,V=good(vis,t['ap']); s=Star(el[(t['sid'],t['st'])],jd,V,e); rng=np.random.default_rng(int(r['gaia_dr4'])%2**31)
    def dr(n): 
        X=s.mu+rng.normal(size=(n,s.d))@s.L.T; g=(X[:,5]>.3*s.mu[5])&(X[:,5]<3*s.mu[5])&(X[:,1]>0)&(X[:,0]>0)&(X[:,3]<.985)&(X[:,3]>=0); return X[g]
    A=dr(20000); B=dr(4000)
    if len(A)<200 or len(B)<NI: out[k]=dict(v=[],note='prior'); continue
    M=rv(A,jd).astype(np.float32); Z=rv(B[:400],jd)
    if len(Z)<NI: out[k]=dict(v=[],note='prior'); continue
    c=[verdict(M,rng.choice([-1,1])*Z[j]+rng.normal(size=len(jd))*e,e) for j in range(NI)]; out[k]=dict(v=c,n=len(jd),D=t['D'],res=r['result_first_run'],own=verdict(M,V,e))
json.dump(out,open(FN,'w'),default=str); print('RESULT inj',len(out),'%.0f s'%(time.time()-t0))
