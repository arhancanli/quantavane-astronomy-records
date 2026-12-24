# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# attack 8: how many heavy events tell the zone from the claim authors' own smooth pairing fit (and from no gap)? conditional score, catalogues drawn from the released fits
import sys; from pop import *
NC,ND=int(sys.argv[1]),int(sys.argv[2]); rng=np.random.default_rng(21); T=[t for t in events(NEWC) if t[1]['mass_1_source']['best']>=44]; X=[samples(n,p,rng,1500) for n,p,c in T]; TP=[(np.log(x[0]/np.median(x[0])),np.log(x[1]/np.median(x[1]))) for x in X]; Ia=Inj(1396417050,9e9); C=Cond(Ia)
M={n:load(n,ND) for n in('gap','pairing','nogap')}; kd,d=load('nogap',40); h=np.mean([ (lambda L:np.interp(C.g1,GR,L[0]/np.maximum(normtab(L[1],L[2]),1e-30))*C.nt(L[1],L[2]))(laws(kd,d,k)) for k in range(40)],0); NM=[20,42,80,160,320]; g1=np.exp(C.g1); lg2=C.lm2
for truth in('gap','pairing','nogap'):
    R=[]
    for c in range(NC):
        kd,d=M[truth]; k=rng.integers(ND); f1,f2,gap,pair=laws(kd,d,k); y=f2[C.sub]*np.exp(lg2); 
        if gap: y=y*((np.exp(lg2)<gap[0])|(np.exp(lg2)>gap[1]))
        T2=np.cumsum(C.V*y,1); ph=(np.interp(C.g1,GR,f1)*g1)*(T2[:,-1] if pair else h/np.interp(C.g1,GR,f1)/1. ); cp=np.cumsum(ph); L=[]
        while len(L)<NM[-1]:
            i=np.searchsorted(cp,rng.random()*cp[-1]); j=np.searchsorted(T2[i],rng.random()*T2[i,-1]); a,b=TP[rng.integers(len(TP))]; s=rng.integers(len(a)); m1=C.g1[i]+a[s]; m2=lg2[min(j,len(lg2)-1)]+b[s]; q=rng.integers(len(a),size=150); x,y_=np.exp(m1+a[q]),np.exp(m2+b[q]); x,y_=np.maximum(x,y_),np.minimum(x,y_)
            if np.median(x)<44: continue
            L.append((x,np.maximum(y_,3.01),np.zeros(150),x*y_/np.mean(x*y_)))
        D=Dat(L); S={n:np.cumsum(scoreC(kd2,d2,range(ND),D,C,h)[1].astype(float),1) for n,(kd2,d2) in M.items()}; R.append([[lme(S['gap'][:,n-1])-lme(S['pairing'][:,n-1]),lme(S['gap'][:,n-1])-lme(S['nogap'][:,n-1])] for n in NM])
        if c%10==9: 
            A=np.array(R)
            for t,nm in enumerate(('zone/pairing','zone/no gap')): print('truth',truth,'cats',c+1,nm,' | '.join('n=%d med %.1f (%.1f,%.1f) >3: %.2f <-3: %.2f'%(n,*np.percentile(A[:,i,t],[50,5,95]),(A[:,i,t]>3).mean(),(A[:,i,t]<-3).mean()) for i,n in enumerate(NM)),flush=True)
    np.save(S_+f'need_{truth}.npy',np.array(R))
print('RESULT need done')
