"""Absolute scale: beam stars and comparison stars against AllWISE (field stars only; the twelve targets are not looked at here)."""
import warnings; warnings.filterwarnings('ignore'); import sys; sys.path.insert(0,'./code')
import numpy as np,pandas as pd,json
from wise_fit import Band,S,H
P0={1:0.67,2:0.59} if len(sys.argv)<2 else {b:json.load(open(H+'data/cal.json'))['W%d'%b]['prior'] for b in (1,2)}
a=pd.read_csv(S+'allwise.csv'); c=np.cos(np.radians(60.55)); A=np.c_[(a.ra-197.23)*c,a.dec+60.55]; out={}
for b in (1,2):
    s=Band(b); s.prior=P0[b]; r=[]
    for k in range(12,len(s.ids)):
        if s.ok[:,k].sum()<60: continue
        d=np.hypot(*(A-s.X[s.ids[k]]).T)*3600; i=d.argmin()
        if d[i]>1.0: continue
        o=s.fit(k,full=False,nit=3); e=s.ew1[s.ids[k]]; r.append((s.kind[k],np.nanmedian(o['F']),s.F0*1e3*10**(-0.4*a['w%dmpro'%b][i]),s.F0*1e3*10**(-0.4*e)))
    r=np.array(r); q=r[:,1]/r[:,2]; p=r[:,1]/r[:,3]; f=r[:,0]==2; out['W%d'%b]=dict(scale=float(np.median(q[f])),prior=float(np.median(p[~f])))
    print('W%d'%b,'mine/AllWISE beam stars %.3f +- %.3f (n %d), comparison stars %.3f +- %.3f'%(np.median(q[f]),1.48*np.median(np.abs(q[f]-np.median(q[f]))),f.sum(),np.median(q[~f]),1.48*np.median(np.abs(q[~f]-np.median(q[~f])))),'| mine/expected from Gaia colour, comparison %.3f, scatter %.2f'%(np.median(p[~f]),1.48*np.median(np.abs(p[~f]/np.median(p[~f])-1))))
json.dump(out,open(H+'data/cal.json','w'))
