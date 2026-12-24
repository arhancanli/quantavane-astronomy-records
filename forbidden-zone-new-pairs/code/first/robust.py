# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
import os
# how far does A hang on choices? other waveform for ten events, other weights of the heavier mass, other sensitivity law; all rows of the samples
import json; import gapcore as c; from gapcore import *
R=[r for r in json.load(open(D_+'first_rows.json')) if len(r)>12]; R.sort(key=lambda r:-r[12]); load=lambda p:(lambda a:(np.maximum(a['m1'],a['m2']).astype(float),np.minimum(a['m1'],a['m2']).astype(float),(1+a['z'].astype(float))**1.1))(np.load(p))
X={r[0]:load(W_+f'pe/{r[0]}.npz') for r in R}
def A(X): Z=[whole(zvec,*x) for x in X.values()]; K=np.array([z[2] for z in Z]); return '%.2f n50 %d K %.1f'%(oddsA(np.array([z[0] for z in Z]),np.array([z[1] for z in Z]))[0],(K>.5).sum(),K.sum())
print('events with samples',len(X),'main',A(X),flush=True); Y=dict(X)
for r in R:
    o=W_+f'pe2/{r[0]}.npz'
    if os.path.exists(o): Y[r[0]]=load(o); a=np.load(o); print('  ',r[0],r[10],'->',str(a['wf'])[4:],'lighter %.0f (%.0f to %.0f)'%tuple(np.percentile(a['m2'],[50,5,95])),'was',r[5],flush=True)
print('other waveform for ten',A(Y)); H=c.H1.copy(); c.H1[:]=1/M1; print('heavier mass weighted flat in the logarithm',A(X),flush=True); c.H1[:]=H
v=c.VTG.copy(); 
for ex in (0.,2.5):
    mc=(M1[:,None]*M2[None,:])**.6/(M1[:,None]+M2[None,:])**.2; c.VTG[:]=mc**ex; c.BG[:]=Btab(G['beta'],GLO,GHI); c.BN[:]=Btab(N['beta']); print('sensitivity as chirp mass to the power',ex,A(X),flush=True)
