# swap rate with many more foreign orbits: every other orbit of the 265, three random time shifts each; the frozen pass line without the twin clause (as the lane's swap)
import sys,time; sys.path.insert(0,'.'); import importlib.util
from c3_lib import *
FG=np.round(np.arange(-4,4.001,.05),2).astype(np.float32); i1=[int(np.argmin(abs(FG-s))) for s in(1,-1)]; i0=int(np.argmin(abs(FG)))
def line(M,V,sg):
    w=1/sg**2; W=w.sum(); m=M-(M@w)[:,None]/W; v=V-(V@w)/W; a=(m*m)@w; b=m@(v*w); c=(v*v)@w; q=c-2*np.outer(b,FG)+np.outer(a,FG**2); mn=q.min(); L=np.log(np.mean(np.exp(-.5*(q-mn)),0)+1e-300); s=0 if L[i1[0]]>=L[i1[1]] else 1; h=FG>=0 if s==0 else FG<=0
    p=np.where(h,np.exp(L-L.max()),0); p/=p.sum(); f=abs((p*FG).sum()); sf=np.sqrt(max((p*FG**2).sum()-f*f,0)); return L[i1[s]]-L[i0]>=8 and abs(f-1)<=2*sf and sf<=.25 and X2.sf(q[:,i1[s]].min(),len(V)-1)>1e-3
vis,el,R,T=load(); t0=time.time()
for n,s0 in (('KOI-7151','2107203009456314496'),('BD+29 2346','1464103812327049984')):
    t=T[('A',s0)]; v,jd,e,V=good(vis,t['ap']); rng=np.random.default_rng(9); k=N=0; hit=[]
    for r in R:
        if r['gaia_dr4']==s0 or time.time()-t0>(50 if n[0]=='K' else 100): continue
        u=T[(r['set'],r['gaia_dr4'])]; mu,L=prior(el[(u['sid'],u['st'])])
        for j in range(3):
            X=mu+rng.normal(size=(3000,L.shape[1]))@L.T; X=X[(X[:,0]>0)&(X[:,1]>0)&(X[:,3]<.985)&(X[:,3]>=0)&(X[:,5]>.3*mu[5])]
            if len(X)<100: break
            if j: X[:,6]+=rng.uniform(0,mu[5])
            M=rv(X,jd); m0=M-(M@(1/e**2))[:,None]/(1/e**2).sum(); D=math.sqrt(np.median((m0**2)@(1/e**2)))
            if D<3: continue
            N+=1; z=line(M.astype(np.float32),V,e); k+=z
            if z: hit.append('%.0f'%mu[5])
    print(n,'foreign orbits',N,'pass',k,'%.1f%% +- %.1f'%(100*k/N,100*math.sqrt(k+1)/N),'periods that pass',hit[:16])
print('RESULT swap')
