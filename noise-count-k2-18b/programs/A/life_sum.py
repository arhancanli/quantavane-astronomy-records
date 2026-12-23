import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,os; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L
from scipy.stats import chi2
OPEN=os.path.exists(L.R+'data/real_K2-18b.npz'); PUBM={'K2-18b':3.2,'TOI-270d':3.4,'TOI-732c':4.3}; PUBK={'K2-18b':10,'TOI-270d':3,'TOI-732c':10}
def lohi(k,n):  # chance with one-sided safety: (k+1)/(n+1)
    return (k+1)/(n+1)
half=None
for null in sys.argv[1].split(','):
    pm=[];pa=[];pk=[]; print('=== null',null)
    for pl in PUBM:
        import glob
        fs=sorted(glob.glob(L.R+f'data/null_{pl}_{null}_*.npz')); 
        if not fs: print(pl,'missing'); continue
        q=[np.load(f) for f in fs]; X=np.concatenate([z['lnB'] for z in q],2).astype(np.float32); nm=list(q[0]['names']); r=np.load(L.R+f'data/real_{pl}.npz' if OPEN else L.R+f'data/real_{pl}_blind.npz'); rn=list(r['names']); R=r['lnB'][[rn.index(n) for n in nm]].min(1)
        hid=[] if (OPEN or pl!='K2-18b') else [nm.index('Dimethyl sulfide')]; R[hid]=-9
        m=X.min(0); M=m.max(0); K=(m>=2).sum(0); n=len(M); p1=(m>=2).mean(); pany=(M>=2).mean(); a=lohi((M>=R.max()).sum(),n); b=lohi((M>=PUBM[pl]).sum(),n); kk=lohi((K>=max(1,(R>=2).sum())).sum(),n)
        i=nm.index('Dimethyl sulfide'); neff=np.log(1-min(pany,.999))/np.log(1-p1) if p1>0 else np.nan
        print(f'{pl:9s} fakes {n} | real M {R.max():.2f} ({nm[int(R.argmax())]}) K {(R>=2).sum()} | p_any {pany:.4f} p_M {a:.4f} p_K {kk:.4f} p_pub(M>={PUBM[pl]}) {b:.4f} p_pubK(>={PUBK[pl]}) {lohi((K>=PUBK[pl]).sum(),n):.4f} | one molecule {p1:.4f} N_eff {neff:.0f} | single reduction only: p_any {(X[0].max(0)>=2).mean():.3f} {(X[1].max(0)>=2).mean():.3f}'+('' if hid else f' | DMS real {R[i]:.2f} alone {lohi((m[i]>=R[i]).sum(),n):.4f}, ln B>=2 alone {(m[i]>=2).mean():.4f}'))
        pm.append(a);pa.append(pany);pk.append(kk)
        for h,g in (('even',slice(0,None,2)),('odd',slice(1,None,2))): 
            if null=='A': print('     half library',h,'p_any %.4f p_M %.4f'%((m[g].max(0)>=2).mean(),lohi((m[g].max(0)>=R[g].max()).sum(),n)),end='')
        if null=='A': print()
    if len(pm)==3: x=-2*np.log(pm).sum(); print('FISHER p_M over three planets: %.5f'%chi2.sf(x,6),'| product of p_any %.6f'%np.prod(pa),'| Fisher of p_K %.5f'%chi2.sf(-2*np.log(pk).sum(),6))
