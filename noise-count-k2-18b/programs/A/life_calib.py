"""Control 1: reproduce the published ln B of TOI-270 d (2607.00950 table 4) molecule by molecule."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,time; sys.path.insert(0,ROOT+'A')
import numpy as np, os, life_core as L
from life_lib import library, ALIAS
if len(sys.argv)>2: L.CIAF=float(sys.argv[2])
pub={}
for l in open(L.R+'data/table4_270d.csv'):
    n,f,a,b=l.strip().split('|'); pub[ALIAS.get(n,n)]=(float(a),float(b) if b!='None' else np.nan)
t=time.time(); P=L.Planet('TOI-270d',N=int(sys.argv[1]) if len(sys.argv)>1 else 8192); D={s:L.load('TOI-270d',s) for s in('JExoRES','JexoPipe')}
b=P.depth(); z={s:L.lnZ(D[s][None,:,2],L.pre(b,D[s][:,3]))[0] for s in D}; print('base',z,round(time.time()-t,1),'s')
lib=library(P.nu); r=[]
for n,(sg,mw) in lib.items():
    m=P.depth(sg,mw); q=[L.lnZ(D[s][None,:,2],L.pre(m,D[s][:,3]))[0]-z[s] for s in D]; r.append((n,q[0],q[1])+pub.get(n,(np.nan,np.nan)))
print('species',len(r),round(time.time()-t,1),'s'); r.sort(key=lambda q:-min(q[1:3]))
for q in r[:12]: print('%-26s mine %5.2f %5.2f  published %5.2f %5.2f'%q)
A=np.array([q[1:] for q in r]); ok=np.isfinite(A).all(1); X=np.r_[A[ok,0],A[ok,1]]; Y=np.r_[A[ok,2],A[ok,3]]
print('common',ok.sum(),'corr %.3f rms %.2f mean diff %.2f'%(np.corrcoef(X,Y)[0,1],np.sqrt(((X-Y)**2).mean()),(X-Y).mean()))
print('not in their table (ln B<=0 there): mine max',[(q[0],round(min(q[1:3]),2)) for q in r if not np.isfinite(q[3])][:6])
w=[q for q in r if np.isfinite(q[3]) and max(abs(q[1]-q[3]),abs(q[2]-q[4]))>1]; print('off by >1:',[(q[0],)+tuple(np.round(q[1:],1)) for q in w])
