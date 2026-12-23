"""ln B of every molecule for the six real spectra. DMS of K2-18 b stays hidden (random offset in data/blind.txt) unless 'open' is given."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,os; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L
from life_lib import library, ALIAS
OPEN='open' in sys.argv; bf=L.R+'data/blind.txt'
if not os.path.exists(bf): open(bf,'w').write(repr(float(np.random.default_rng().uniform(-3,3))))
off=float(open(bf).read())
for pl in sys.argv[1].split(','):
    P=L.Planet(pl); lib=library(P.nu); b=P.depth(); o=[]; S=[L.load(pl,s) for s in('JExoRES','JexoPipe')]; z=[L.lnZ(d[None,:,2],L.pre(b,d[:,3]))[0] for d in S]
    for n,v in lib.items(): m=P.depth(*v); o.append([L.lnZ(d[None,:,2],L.pre(m,d[:,3]))[0]-zz for d,zz in zip(S,z)])
    o=np.array(o); nm=list(lib)
    if pl=='K2-18b' and not OPEN: o[nm.index('Dimethyl sulfide')]+=off
    np.savez(L.R+f'data/real_{pl}{"" if OPEN else "_blind"}.npz',lnB=o,names=np.array(nm)); m=o.min(1); k=np.argsort(-m); vis=[i for i in k if not(pl=='K2-18b' and not OPEN and nm[i]=='Dimethyl sulfide')]
    print(pl,'molecules',len(nm),'K',int((m[vis]>=2).sum()),'M %.2f'%m[vis[0]],[(nm[i],round(float(o[i,0]),1),round(float(o[i,1]),1)) for i in vis[:12]],'(DMS hidden)' if len(vis)<len(k) else '')
