"""The same prediction with program B (ref_life.py). life_pred_ref.py K"""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,time; sys.path.insert(0,ROOT+'B')
import numpy as np, ref_life as R
K=int(sys.argv[1]); p='TOI-270d'; s=R.Search(p,'gas'); lib=R.library(s.nu); lib={k:v for k,v in lib.items() if k not in s.base and k!='DMS (authors figure)'}; rng=np.random.default_rng(616); e=[x[:,3] for x in s.S]; Y=[x[:,2] for x in s.S]; print('START',K,len(lib),time.ctime(),flush=True)
def draws(sig,k):
    t=s.tmpl(sig); z,g,l,A=s.ev(t,Y[0][None,:],e[0]); w=np.exp(l[0]-l[0].max()); i=rng.choice(s.N,k,p=w/w.sum()); T=A[0][i][:,None]*t[i]; W=1/e[0]**2; return T-((T-Y[0])@W/W.sum())[:,None]
G=['Isobutene','Methacrylonitrile','Benzonitrile']; b=[s.ev(s.tmpl(),y[None,:],x)[0][0] for y,x in zip(Y,e)]; B=np.array([np.mean([s.ev(s.tmpl(lib[g]),y[None,:],x)[0][0]-q for y,x,q in zip(Y,e,b)]) for g in G]); w=np.exp(B); w/=w.sum(); print('mean ln B',np.round(B,2),'weights',np.round(w,2),flush=True)
g=rng.choice(3,K,p=w); TR=np.empty((K,s.n))
for j,x in enumerate(G): TR[g==j]=draws(lib[x],(g==j).sum())
T=np.vstack([draws(None,K),TR]); d=Y[0]-Y[1]; v=e[0]**2+e[1]**2; d=d-(d/v).sum()/(1/v).sum(); rho=1-(d*d/v).sum()/(s.n-1); z=rng.standard_normal((3,2*K,s.n)); D=[T+x*(np.sqrt(rho)*z[0]+np.sqrt(1-rho)*z[1+i]) for i,x in enumerate(e)]
f=lambda y,x:(y-(y/x**2).sum(-1,keepdims=True)/(1/x**2).sum())/x
def cc(x,y): x=x-x.mean(-1,keepdims=True); y=y-y.mean(-1,keepdims=True); return (x*y).sum(-1)/np.sqrt((x*x).sum(-1)*(y*y).sum(-1))
r=np.median([cc(f(u,x),f(y,x2)) for u,x in zip(D,e) for y,x2 in zip(Y,e)],0)
o1=s.run(D,e,lib)[0].min(0); o2=s.run([(u+y)/2 for u,y in zip(D,Y)],[x/np.sqrt(2) for x in e],lib)[0].min(0)
np.savez_compressed('pred_ref.npz',r=r.astype(np.float32),one=o1.astype(np.float16),both=o2.astype(np.float16),names=np.array(list(lib)),K=K,gas=g); print('RESULT',K,'finite',bool(np.isfinite(o1).all() and np.isfinite(o2).all()),time.ctime(),flush=True)
