"""Neighbour brightness out to 45 arcsec for the SPHEREx step (same fit, wider pixels)."""
import sys; sys.path.insert(0,'./code')
import numpy as np,pickle
from wise_fit import Band,S
O={}; 
for b in (1,2):
    s=Band(b); g0=s.groups; s.groups=lambda k,full,rn=46,dm=5.5:g0(k,full,rn,dm)
    n=np.load(S+'ser_w%d.npz'%b)
    for k in range(len(s.ids)):
        if s.kind[k]>1: continue
        o=s.fit(k,full=bool(s.kind[k]==0),rfit=10.5,nit=3); O.setdefault(k,dict(inner=o['inner'])); O[k]['nb%d'%b]={j:float(v)/s.scale for j,v in o['nb'].items()}; O[k]['F%d'%b]=float(np.nanmedian(o['F']/n['zp']/s.scale)); 
    print('band',b,'done',flush=True)
pickle.dump(dict(ids=s.ids,kind=s.kind,X=s.X,ew1=s.ew1,bright=s.bright,star=O),open(S+'scene.pkl','wb')); print('RESULT ok')
