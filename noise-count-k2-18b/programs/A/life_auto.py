"""How alike are neighbouring channels? lag-1 correlation of the normalised residuals (flat line, and a quadratic removed) for every MIRI spectrum at hand; L 168-9 b and GJ 367 b are thought to be bare rocks = instrument only."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L
rng=np.random.default_rng(1)
def ac(y,e,deg):
    x=np.linspace(-1,1,len(y)); A=np.vander(x,deg+1)/e[:,None]; Q,_=np.linalg.qr(A); r=y/e; r=r-(r@Q)@Q.T if r.ndim>1 else r-Q@(Q.T@r); return (r[...,1:]*r[...,:-1]).sum(-1)/(r*r).sum(-1),(r*r).sum(-1)/(len(y)-deg-1) if r.ndim==1 else 0
S={f'{p} {s}':L.load(p,s) for p in('K2-18b','TOI-270d','TOI-732c') for s in('JExoRES','JexoPipe')}
for p in('L168-9b','GJ1214b','GJ367b'): S[p+' (no claim)']=np.genfromtxt(L.R+f'data/spec_{p}_one.csv',delimiter=',',skip_header=1)
for s in('SPARTA','exoTEDRF','Eureka'):
    d=np.genfromtxt(L.R+f'data/luque_{s}_K2-18b_MIRI_LRS_R70.csv',delimiter=',',skip_header=1)[1:]; S['K2-18b Luque '+s]=np.c_[d[:,:3],d[:,3:].mean(1)]
for n,d in S.items():
    o=[]
    for deg in(0,2):
        a,c=ac(d[:,2],d[:,3],deg); f=np.array([ac(rng.standard_normal(len(d))*d[:,3],d[:,3],deg)[0] for _ in range(4000)]); o.append('lag-1 %+.2f (white noise %+.2f +- %.2f, chance %.3f) chi2r %.2f'%(a,f.mean(),f.std(),(f>=a).mean(),c))
    print('%-24s n %d | flat: %s | quadratic: %s'%(n,len(d),*o))
