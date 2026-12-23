"""DMS alone at K2-18 b with many fakes, and the chance that ANY molecule does as well as DMS did (look-elsewhere)."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,glob; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L
from life_lib import library
from life_run import fakes
from scipy.stats import norm
pl='K2-18b'; P=L.Planet(pl); lib=library(P.nu,only=1); v=lib['Dimethyl sulfide']; a,b=L.load(pl,'JExoRES'),L.load(pl,'JexoPipe'); pb=P.depth(); px=P.depth(*v); r=np.load(L.R+'data/real_K2-18b.npz'); real=r['lnB'][list(r['names']).index('Dimethyl sulfide')].min(); s=lambda p:norm.isf(p)
for null in ('A','C','D','E12'):
    n=0; K=20000; rng=np.random.default_rng(909)
    for _ in range(5): fa,fb,_i=fakes(pl,P,null,K,rng); m=np.minimum(*[L.lnZ(D,L.pre(px,d[:,3]))-L.lnZ(D,L.pre(pb,d[:,3])) for D,d in((fa,a),(fb,b))]); n+=(m>=real).sum()
    loc=(n+1)/(5*K+1); X=np.concatenate([np.load(f)['lnB'] for f in glob.glob(L.R+f'data/null_{pl}_{null}_*.npz')],2).astype(float).min(0).max(0); glo=((X>=real).sum()+1)/(len(X)+1)
    print('null',null,'DMS real %.2f | DMS alone %.5f (%.1f sigma one-sided, %d hits) | any of 156 molecules as good as DMS %.4f (%.1f sigma) | factor %.0f'%(real,loc,s(loc),n,glo,s(glo),glo/loc),flush=True)
