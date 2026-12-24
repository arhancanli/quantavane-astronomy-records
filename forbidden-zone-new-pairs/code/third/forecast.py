# the forecast of code/second/ahead.py with one change: the heavier masses of the later pairs are taken from the 42 pairs themselves (mode 'pairs') or from the fit to the old pairs as before (mode 'law')
# usage: python forecast.py 40 1500 pairs
# paths: P = folder of this package, W_ = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _s.dont_write_bytecode=True; P=_o.path.dirname(_o.path.dirname(_o.path.dirname(_o.path.abspath(__file__))))+'/'; _s.path.insert(0,P+'code/second'); W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'
from pop import *
S_=W_+'third/'; _o.makedirs(S_,exist_ok=True)   # its own folder, so that nothing of the second program is overwritten
NC,ND=int(sys.argv[1]),int(sys.argv[2]); rng=np.random.default_rng(23); T=[t for t in events(NEWC) if t[1]['mass_1_source']['best']>=44]; X=[samples(n,p,rng,4000) for n,p,c in T]; TP=[(np.log(x[0]/np.median(x[0])),np.log(x[1]/np.median(x[1]))) for x in X]; C=Cond(Inj(1396417050,9e9)); D0=Dat([x[:3] for x in X])
M={n:load(n,ND) for n in('gap','pairing')}; kd,d=load('nogap',40); h=np.mean([ (lambda L:np.interp(C.g1,GR,L[0]/np.maximum(normtab(L[1],L[2]),1e-30))*C.nt(L[1],L[2]))(laws(kd,d,k)) for k in range(40)],0); NM=[40,80,120,200,320]; g1=np.exp(C.g1); lg2=C.lm2
B={n:scoreC(kk,dd,range(ND),D0,C,h)[0] for n,(kk,dd) in M.items()}; print('start: ln odds zone against smooth fit %.2f, effective draws %.0f and %.0f'%(lme(B['gap'])-lme(B['pairing']),ess(B['gap']),ess(B['pairing'])),flush=True); J=np.interp(C.g1,GR,laws(kd,d,0)[0])
POOL=np.concatenate([x[0][:1000] for x in X]); POOL=POOL[(POOL>20.5)&(POOL<299)]; MODE=sys.argv[3]; CNT=np.zeros(4)   # true heavier masses taken from the 42 pairs themselves
for truth in('gap','pairing'):
    R=[]; w=np.exp(B[truth]-B[truth].max()); w/=w.sum()
    for c in range(NC):
        kd,d=M[truth]; k=rng.choice(ND,p=w); f1,f2,gap,pair=laws(kd,d,k); y=f2[C.sub]*np.exp(lg2)
        if gap: y=y*((np.exp(lg2)<gap[0])|(np.exp(lg2)>gap[1]))
        T2=np.cumsum(C.V*y,1); cp=np.cumsum(h*g1); L=[]     # heavier masses as found, the same for both
        while len(L)<NM[-1]:
            i=np.searchsorted(cp,rng.random()*cp[-1]) if MODE=='law' else int(abs(C.g1-np.log(POOL[rng.integers(len(POOL))])).argmin()); j=np.searchsorted(T2[i],rng.random()*T2[i,-1]); a,b=TP[rng.integers(len(TP))]; s=rng.integers(len(a)); m1=C.g1[i]+a[s]; m2=lg2[min(j,len(lg2)-1)]+b[s]; q=rng.integers(len(a),size=150); x,y_=np.exp(m1+a[q]),np.exp(m2+b[q]); x,y_=np.maximum(x,y_),np.minimum(x,y_)
            if np.median(x)<44: continue
            CNT+=[1,np.median(x)>75,np.median(x)>95,np.exp(lg2[min(j,len(lg2)-1)])>113]
            L.append((x,np.maximum(y_,3.01),np.zeros(150),x*y_/np.mean(x*y_)))
        D=Dat(L); S={n:np.cumsum(scoreC(kk,dd,range(ND),D,C,h)[1].astype(float),1)+B[n][:,None] for n,(kk,dd) in M.items()}; R.append([lme(S['gap'][:,n-1])-lme(S['pairing'][:,n-1]) for n in NM])
        if c%10==9 or c==NC-1: A=np.array(R); print('truth',truth,'cats',c+1,' | '.join('more=%d med %.1f (%.1f,%.1f) >3: %.2f <-3: %.2f'%(n,*np.percentile(A[:,i],[50,5,95]),(A[:,i]>3).mean(),(A[:,i]<-3).mean()) for i,n in enumerate(NM)),flush=True)
    np.save(S_+f'ahead_{truth}.npy',np.array(R))
    print('truth',truth,'pairs drawn %d, share with observed heavier mass above 75: %.3f, above 95: %.3f, true lighter hole beyond 113: %.4f'%(CNT[0],*(CNT[1:]/CNT[0])),flush=True); CNT[:]=0
print('RESULT ahead',MODE,'done')
