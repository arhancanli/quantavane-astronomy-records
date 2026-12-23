"""Secondary, not in the frozen rule: are the three spectra alike by more than chance? (Binet 2026 fig. 3: r = 0.43, 0.36, 0.27)"""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L
from life_run import fakes
from itertools import combinations
PLS=['K2-18b','TOI-270d','TOI-732c']; rng=np.random.default_rng(77); K=20000
S={p:[L.load(p,s) for s in('JExoRES','JexoPipe')] for p in PLS}
def norm(y,e): w=1/e**2; m=(y*w).sum(-1,keepdims=True)/w.sum(); return (y-m)/e
def cc(X,Y,a,b):   # overlap of the bins, plain Pearson of the normalised residuals
    ia=[i for i,x in enumerate(a) if abs(b-x).min()<.02]; ib=[int(abs(b-a[i]).argmin()) for i in ia]; x=X[...,ia]; y=Y[...,ib]; x=x-x.mean(-1,keepdims=True); y=y-y.mean(-1,keepdims=True); return (x*y).sum(-1)/np.sqrt((x*x).sum(-1)*(y*y).sum(-1)),len(ia)
def stat(D):  # D[p][pipe] normalised
    o=[]
    for p,q in combinations(PLS,2): o.append(np.median([cc(D[p][i],D[q][j],S[p][i][:,0],S[q][j][:,0])[0] for i in(0,1) for j in(0,1)],axis=0))
    return np.array(o)
real=stat({p:[norm(d[:,2],d[:,3]) for d in S[p]] for p in PLS}); print('real r',np.round(real,2),'mean %.3f'%real.mean(),'common bins',[cc(S[p][0][:,2],S[q][0][:,2],S[p][0][:,0],S[q][0][:,0])[1] for p,q in combinations(PLS,2)])
for null in ('B','A','D'):
    F={}
    for p in PLS:
        P=L.Planet(p); a,b,_=fakes(p,P,null,K,rng); F[p]=[norm(a,S[p][0][:,3]),norm(b,S[p][1][:,3])]
    r=stat(F); m=r.mean(0); print('null',null,'mean r of fakes %.3f sd %.3f'%(m.mean(),m.std()),'chance of mean r >= real: %.5f'%((m>=real.mean()).mean()),'single pairs',[round(float((r[k]>=real[k]).mean()),4) for k in range(3)])
