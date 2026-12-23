"""upper limit on the share of faint satellites on the classical plane; difference to the classical; other cuts; uses the second program"""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/satplane_limit.py
sys.argv=['x','P','0']+sys.argv[1:]
exec(open('code/satplane_second.py').read())
def f1(T,K=None,cmask=None):
    t=sum(T); p=np.exp(t-t.max()); 
    if K is not None: p=p[:,K:K+1,:]
    q=p.sum((1,2)); q/=q.sum(); return q,np.cumsum(q)
Fg=[s.g4 for s in H4 if s.f]; Cg=[s.g4 for s in H4 if not s.f]
print('limits on f of the faint satellites, 95 percent (median), at fixed concentration k:')
for K in(6,9,11,13,15): q,c=f1(Fg,K); q2,c2=f1(Cg,K); print('  k=%5.1f (rms angle %.0f deg): faint f=%.2f <%.2f | classical f=%.2f >%.2f | P(faint<classical)=%.4f'%(kap[K],np.degrees(np.sqrt(2/kap[K])),np.interp(.5,c,ff),np.interp(.95,c,ff),np.interp(.5,c2,ff),np.interp(.05,c2,ff),float((q2*np.concatenate([[0],c[:-1]])).sum())))
# joint: same k,c for both
A,B=sum(Fg),sum(Cg); num=0;tot=0;fp=np.zeros(40)
for k in range(18):
    for c in range(21):
        a=np.exp(A[:,k,c]-A.max()); b=np.exp(B[:,k,c]-B.max()); tot+=a.sum()*b.sum(); num+=sum(b[i]*a[:i].sum() for i in range(40)); fp+=a*b.sum()
fp/=fp.sum(); print('  same shape for both, k and c averaged: P(f faint < f classical)=%.4f ; f faint = %.2f, 95%% upper limit %.2f'%(num/tot,np.interp(.5,np.cumsum(fp),ff),np.interp(.95,np.cumsum(fp),ff)))
for nm,sel in(('nearer than 60 kpc',lambda s:s.d['dgc']<60),('60 kpc and beyond',lambda s:s.d['dgc']>=60),('M_V<-4',lambda s:s.d['MV']<-4),('M_V>=-4',lambda s:s.d['MV']>=-4)):
    T=[s for s in H4 if s.f and sel(s)]
    if not T: continue
    q,c=f1([s.g4 for s in T]); j=[s.g4[:,13,17] for s in T]; print('  faint %-20s n=%2d ln B %.2f f=%.2f (<%.2f) ; +cone %.1f, chance %.1f'%(nm,len(T),L(sum(s.g4 for s in T)),np.interp(.5,c,ff),np.interp(.95,c,ff),sum(wc(s.w4,s,1) for s in T),sum((s.cos>=.8).mean() for s in T)))
