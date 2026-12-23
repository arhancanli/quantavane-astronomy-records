"""Second visit to TOI-270 d, only the three named gases, many fakes. life_pred3.py K seed"""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,time; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L
from life_lib import library
from life_run import rho
K,seed=int(sys.argv[1]),int(sys.argv[2]); pl='TOI-270d'; rng=np.random.default_rng(seed); print('START',K,seed,time.ctime(),flush=True)
P=L.Planet(pl); lib=library(P.nu); a,b=L.load(pl,'JExoRES'),L.load(pl,'JexoPipe'); n=len(a); r=rho(pl); c=np.sqrt(r); G3=['Isobutene','Methacrylonitrile','Benzonitrile']
def draws(m,k):
    pr=L.pre(m,a[:,3]); C=a[:,2]-np.average(a[:,2],weights=pr['w']); l=pr['c']@C-.5*pr['q']+np.log(np.maximum(1/np.maximum(m[1],1e-3),1e-9)); lo=pr['mb']-13.8*m[1]; hi=pr['mb']+2.303*m[1]; db=np.average(a[:,2],weights=pr['w'])
    l=np.where(m[2]&(db>lo)&(db<hi),l,-1e9); w=np.exp(l-l.max()); w/=w.sum(); i=rng.choice(len(w),k,p=w); return m[0][i]-pr['mb'][i][:,None]+db
b0=P.depth(); z0=[L.lnZ(d[None,:,2],L.pre(b0,d[:,3]))[0] for d in (a,b)]; M3={g:P.depth(*lib[g]) for g in G3}; B=np.array([np.mean([L.lnZ(d[None,:,2],L.pre(M3[g],d[:,3]))[0]-z for d,z in zip((a,b),z0)]) for g in G3]); w=np.exp(B); w/=w.sum(); print('mean ln B',G3,np.round(B,2),'weights',np.round(w,2))
import csv; W=csv.writer(open(f'pred3_{seed}.csv','w')); W.writerow(['truth','error_scale','best3_both','best3_one'])
for sc in (1.,1.2):
    for truth in ('noise','real'):
        g=rng.choice(3,K,p=w)
        if truth=='noise': T=draws(b0,K)
        else:
            T=np.empty((K,n))
            for j,x in enumerate(G3): q=g==j; T[q]=draws(M3[x],q.sum())
        z=rng.standard_normal((3,K,n)); D=[T+sc*(c*z[0]+np.sqrt(1-r)*z[1+i])*s[:,3] for i,s in enumerate((a,b))]; o=np.empty((2,3,K))
        for i,s in enumerate((a,b)):
            l0=L.lnZ(D[i],L.pre(b0,s[:,3]))
            for j,x in enumerate(G3): o[i,j]=L.lnZ(D[i],L.pre(M3[x],s[:,3]))-l0
        both=o.min(0).max(0); one=o[0].max(0); pc=np.percentile(both,[5,16,50,84,95]); print(truth,sc,'pct',np.round(pc,2),'| both >=2: %.4f >=1: %.4f >=0.5: %.4f >=0: %.4f | one reduction >=2: %.4f'%tuple([(both>=t).mean() for t in(2,1,.5,0)]+[(one>=2).mean()]),flush=True)
        for u,v in zip(both,one): W.writerow([truth,sc,'%.3f'%u,'%.3f'%v])
print('RESULT',time.ctime(),flush=True)
