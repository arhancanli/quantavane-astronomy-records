"""null runs: life_run.py planet null K seed"""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,time,os; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L
from life_lib import library
def rho(pl):
    a,b=L.load(pl,'JExoRES'),L.load(pl,'JexoPipe'); d=a[:,2]-b[:,2]; w=1/(a[:,3]**2+b[:,3]**2); d=d-(d*w).sum()/w.sum(); return 1-(d*d*w).sum()/(len(d)-1)
def fakes(pl,P,null,K,rng,phi=.3):
    a,b=L.load(pl,'JExoRES'),L.load(pl,'JexoPipe'); r=rho(pl); m=P.depth(); n=len(a)
    if null=='B': T=np.full((K,n),np.average(a[:,2],weights=1/a[:,3]**2)); f=1.
    else:
        pr=L.pre(m,a[:,3]); C=a[:,2]-np.average(a[:,2],weights=pr['w']); l=pr['c']@C-.5*pr['q']+np.log(np.maximum(1/np.maximum(m[1],1e-3),1e-9)); lo=pr['mb']-13.8*m[1]; hi=pr['mb']+2.303*m[1]; db=np.average(a[:,2],weights=pr['w'])
        l=np.where(m[2]&(db>lo)&(db<hi),l,-1e9); w=np.exp(l-l.max()); w/=w.sum(); i=rng.choice(len(w),K,p=w); T=m[0][i]-pr['mb'][i][:,None]+db; f=1.
        if null=='C':
            x2=(C*C*pr['w']).sum()-2*l.max(); c2=[]
            for s in (a,b):
                q=L.pre(m,s[:,3]); y=s[:,2]-np.average(s[:,2],weights=q['w']); c2.append(((y*y*q['w']).sum()+(q['q']-2*q['c']@y)[m[2]].min())/(n-3))
            f=np.sqrt(np.maximum(c2,1.))
    if null[0]=='E': f=int(null[1:])/10.
    if null[0]=='D' and len(null)>1: phi=int(null[1:])/100.
    f=np.ones(2)*f; z=rng.standard_normal((3,K,n))
    if null[0]=='D':
        for j in range(1,n): z[:,:,j]=phi*z[:,:,j-1]+np.sqrt(1-phi**2)*z[:,:,j]
    c=np.sqrt(r); return T+(c*z[0]+np.sqrt(1-r)*z[1])*a[:,3]*f[0], T+(c*z[0]+np.sqrt(1-r)*z[2])*b[:,3]*f[1], (r,f)
def search(P,pairs,errs,lib,verbose=False):
    """pairs: list of K x nb arrays (one per reduction) -> ln B array [reduction, molecule, K]"""
    b=P.depth(); z=[L.lnZ(d,L.pre(b,e)) for d,e in zip(pairs,errs)]; out=np.empty((len(pairs),len(lib),len(pairs[0])),np.float32)
    for k,(n,(s,mw)) in enumerate(lib.items()):
        m=P.depth(s,mw)
        for i,(d,e) in enumerate(zip(pairs,errs)): out[i,k]=L.lnZ(d,L.pre(m,e))-z[i]
        if verbose and k%40==0: print(k,n,time.ctime(),flush=True)
    return out
if __name__=='__main__':
    pl,null,K,seed=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); rng=np.random.default_rng(seed); print('START',pl,null,K,time.ctime(),flush=True)
    P=L.Planet(pl); lib=library(P.nu); a,b=L.load(pl,'JExoRES'),L.load(pl,'JexoPipe'); fa,fb,info=fakes(pl,P,null,K,rng); print('rho %.3f'%info[0],'scale',np.round(info[1],2),'molecules',len(lib),flush=True)
    o=search(P,[fa,fb],[a[:,3],b[:,3]],lib,True); np.savez_compressed(L.R+f'data/null_{pl}_{null}_{seed}.npz',lnB=o.astype(np.float16),names=np.array(list(lib)))
    m=o.min(0); M=m.max(0); print('RESULT',pl,null,'p_any %.4f'%(M>=2).mean(),'median M %.2f 95%% %.2f 99%% %.2f'%tuple(np.percentile(M,[50,95,99])),'mean p of one %.4f'%(m>=2).mean(),time.ctime(),flush=True)
