# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# neighbouring rows of the sample files are not independent: the 42 heavy pairs with the middle 4,000 rows (used at first), 4,000 random rows and all rows
import json; from gapcore import *
R=[r[0] for r in json.load(open(D_+'first_rows.json')) if len(r)>12]; Z={k:[] for k in('middle','random','all')}; S=[]; rng=np.random.default_rng(4)
for n in R:
    a=np.load(W_+f'pe/{n}.npz'); m1,m2=np.maximum(a['m1'],a['m2']).astype(float),np.minimum(a['m1'],a['m2']).astype(float); w=(1+a['z'].astype(float))**1.1; N0=len(m1); b=(N0-min(4000,N0))//2; q=dict(middle=slice(b,b+4000),random=rng.permutation(N0)[:4000],all=slice(None)); S.append([np.median(m2[q[k]])-np.median(m2) for k in('middle','random')])
    for k in Z: Z[k].append(whole(zvec,m1[q[k]],m2[q[k]],w[q[k]])[:2])
S=np.array(S); print('events',len(R),'shift of the median lighter mass against all rows: middle rows rms %.2f largest %.2f, random rows rms %.2f largest %.2f'%(S[:,0].std(),abs(S[:,0]).max(),S[:,1].std(),abs(S[:,1]).max()))
print('RESULT rows A',{k:round(float(oddsA(np.array([z[0] for z in v]),np.array([z[1] for z in v]))[0]),2) for k,v in Z.items()})
