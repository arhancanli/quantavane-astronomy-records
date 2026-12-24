# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
import sys; from pop import *
import time; ND=int(sys.argv[1]); rng=np.random.default_rng(1); T=events(NEWC); X=[samples(n,p,rng,3000) for n,p,c in T]; med=np.array([np.median(x[0]) for x in X]); tm=np.array([p['mass_1_source']['best'] for n,p,c in T]); print('new',len(T),'PE',sum(x[4]=='PE' for x in X),'>=28',(tm>=28).sum(),'>=44',(tm>=44).sum())
INF=9e9; T0=1396417050; Ia=Inj(T0,INF,m2min=5.); Ic=Inj(T0,INF,cut=28.); print('inj found',Ia.n); xx=lambda x:(x[0],x[1],x[2])
big=np.array([p['mass_2_source']['best']>=5 for n,p,c in T]); print('m2>=5:',big.sum()); Da=Dat([xx(x) for x,b in zip(X,big) if b]); D28=Dat([xx(x) for x,t in zip(X,tm) if t>=28]); D44=Dat([xx(x) for x,t in zip(X,tm) if t>=44]); C=Cond(Ia); print('VT fit rms pull %.2f'%C.rms)
# common weight of the heavier mass for the conditional score = detected m1 law of the no-gap fit
kd,d=load('nogap',40); h=np.mean([ (lambda L:np.interp(C.g1,GR,L[0]/np.maximum(normtab(L[1],L[2]),1e-30))*C.nt(L[1],L[2]))(laws(kd,d,k)) for k in range(40)],0)
R={}; O={}
for n in ('nogap','gap','LVK_broken','LVK_broken_gap','pairing'):
    t=time.time(); N1=ND if n!='pairing' else 3*ND; kd,d=load(n,N1); K=range(N1); J2,e2,v2=score(kd,d,K,D28,Ic); L,e3=scoreC(kd,d,K,D44,C,h); R[n]=(lme(J2),lme(L)); O[n+'_J28']=J2; O[n+'_C']=L; O[n+'_e28']=np.log(np.mean(np.exp(e2.astype(float)),0)); O[n+'_eC']=np.log(np.mean(np.exp(e3.astype(float)),0))
    print('%-15s m1>=28 %.2f (ess %.0f) | cond m1>=44 %.2f (ess %.0f) | mean var %.1f | %.0f s'%(n,R[n][0],ess(J2),R[n][1],ess(L),v2.mean(),time.time()-t),flush=True)
np.savez(S_+'score_new.npz',names=[t[0] for t in T],tm=tm,**O); r=R['nogap']; print('RESULT relative to SP2P no gap:'); [print('  %-15s %+.2f %+.2f'%(n,*(np.array(R[n])-r))) for n in R]
