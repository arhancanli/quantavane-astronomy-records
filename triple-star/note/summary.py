import sys,os,json; os.chdir('.'); sys.path.insert(0,'code'); import numpy as np, joint as J
Z=np.load('data/chain_1.npz'); C,L=Z['C'],Z['L']; n=len(C); X=C[n//2:].reshape(-1,C.shape[2]); l=L[n//2:].ravel(); print('samples',X.shape,'best',l.max(), 'halves', [np.round(np.median(C[a:b].reshape(-1,C.shape[2])[:,5:7],0),4).tolist() for a,b in ((n//2,3*n//4),(3*n//4,n))])
rng=np.random.default_rng(1); S=X[rng.choice(len(X),400,replace=False)]; D=[J.setup(q) for q in S]
q=lambda v:'%.4g %.2g %.2g'%(np.median(v),np.median(v)-np.percentile(v,16),np.percentile(v,84)-np.median(v))
for k in ['MA','RA','MB','MC','RC','P','T','ec','om','cosi','cin','fC','K1','gam','ljit','dOm','ao','ai','aA','aAB']: print(k,q([d[k] for d in D]))
print('inc outer',q([np.degrees(np.arccos(d['cosi'])) for d in D]),'inner',q([np.degrees(np.arccos(abs(d['cin']))) for d in D]),'dOm deg',q([np.degrees(d['dOm']) for d in D]))
b=X[l.argmax()]; 
for s,tag in ((1,'pro'),):
    print(tag,{k:round(float(v),1) for k,v in J.lnp(b,1,True).items()})
try:
    Y=np.load('data/chain_-1.npz'); print('retro best',Y['L'].max(),'pro best',Z['L'].max())
except Exception as e: print(e)
for nm,t0 in (('Jan',4413.77),('Mar',4491.68),('Feb behind',4451.1),('retro-like',0)):
    if not t0: continue
    t=np.arange(t0-1.2,t0+1.2,.004); F=np.array([J.flux(J.setup(x),t,1) for x in S[:300]]); m=F.min(1); tm=t[F.argmin(1)]; k=m<-.0005
    print(nm,'depth%',np.round(-100*np.percentile(m,[2.5,16,50,84,97.5]),2),'tmin',np.round(np.percentile(tm[k],[2.5,16,50,84,97.5]),3),'frac<1%',np.mean(m>-.01),'none',np.mean(~k))
