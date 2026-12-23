"""Prediction for a second MIRI visit to TOI-270 d. life_pred.py K seed
N: only the undisputed gases (null A of the rule). R: one of the three gases named in Holmberg et al. 2026, with abundance and temperature as the first visit allows."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,time; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L
from life_lib import library
from life_run import rho,fakes,search
K,seed=int(sys.argv[1]),int(sys.argv[2]); out=sys.argv[3]; pl='TOI-270d'; rng=np.random.default_rng(seed); print('START pred',K,seed,time.ctime(),flush=True)
P=L.Planet(pl); lib=library(P.nu); a,b=L.load(pl,'JExoRES'),L.load(pl,'JexoPipe'); n=len(a); r=rho(pl); c=np.sqrt(r); G3=['Isobutene','Methacrylonitrile','Benzonitrile']
def draws(m,k):      # spectra drawn from the fit of model m to the first visit, as in life_run.fakes
    pr=L.pre(m,a[:,3]); C=a[:,2]-np.average(a[:,2],weights=pr['w']); l=pr['c']@C-.5*pr['q']+np.log(np.maximum(1/np.maximum(m[1],1e-3),1e-9)); lo=pr['mb']-13.8*m[1]; hi=pr['mb']+2.303*m[1]; db=np.average(a[:,2],weights=pr['w'])
    l=np.where(m[2]&(db>lo)&(db<hi),l,-1e9); w=np.exp(l-l.max()); w/=w.sum(); i=rng.choice(len(w),k,p=w); return m[0][i]-pr['mb'][i][:,None]+db
b0=P.depth(); z0=[L.lnZ(d[None,:,2],L.pre(b0,d[:,3]))[0] for d in (a,b)]; M3={g:P.depth(*lib[g]) for g in G3}; B={g:np.mean([L.lnZ(d[None,:,2],L.pre(M3[g],d[:,3]))[0]-z for d,z in zip((a,b),z0)]) for g in G3}
w=np.exp([B[g] for g in G3]); w/=w.sum(); print('mean ln B',{g:round(float(B[g]),2) for g in G3},'weights',np.round(w,2),flush=True)
g=rng.choice(3,K,p=w); TR=np.empty((K,n))
for j,x in enumerate(G3): q=g==j; TR[q]=draws(M3[x],q.sum())
TN=draws(b0,K); T=np.vstack([TN,TR]); z=rng.standard_normal((3,2*K,n)); A2=T+(c*z[0]+np.sqrt(1-r)*z[1])*a[:,3]; B2=T+(c*z[0]+np.sqrt(1-r)*z[2])*b[:,3]
f=lambda y,e:(y-(y/e**2).sum(-1,keepdims=True)/(1/e**2).sum())/e
def cc(x,y): x=x-x.mean(-1,keepdims=True); y=y-y.mean(-1,keepdims=True); return (x*y).sum(-1)/np.sqrt((x*x).sum(-1)*(y*y).sum(-1))
R=np.median([cc(f(u,eu[:,3]),f(v[:,2],v[:,3])) for u,eu in((A2,a),(B2,b)) for v in(a,b)],0)
chi=((f(A2,a[:,3]))**2).sum(1)
o1=search(P,[A2,B2],[a[:,3],b[:,3]],lib).min(0); print('single visit done',time.ctime(),flush=True)
s=np.sqrt(2); o2=search(P,[(A2+a[:,2])/2,(B2+b[:,2])/2],[a[:,3]/s,b[:,3]/s],lib).min(0)
np.savez_compressed(out,r=R.astype(np.float32),chi=chi.astype(np.float32),one=o1.astype(np.float16),both=o2.astype(np.float16),names=np.array(list(lib)),K=K,gas=g)
print('RESULT pred',K,seed,'finite',bool(np.isfinite(o1).all() and np.isfinite(o2).all()),time.ctime(),flush=True)
