# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# attack 3/4: the no-gap alternative published by one of the claim's author groups (Antonini et al. 2610.09834): both holes drawn from ONE mass law and ordered, p(m1,m2) ~ f(m1) f(m2) q^b (b=0 pure ordering). Own fit to the OLD events (affine-invariant sampler), then scored on the new
import sys,time; from pop import *
NW,NSTEP=int(sys.argv[1]),int(sys.argv[2]); rng=np.random.default_rng(31); T0=1396417050; xx=lambda x:(x[0],x[1],x[2])
To=events(OLDC); Xo=[(n,samples(n,p,rng,700)) for n,p,c in To]; print('old',len(To),'PE',sum(x[4]=='PE' for _,x in Xo)); Do=Dat([xx(x) for n,x in Xo if not n.startswith('GW231123')]); Io=Inj(0,T0)
PN=['alpha1_m1','alpha2_m1','mb_m1','lam_m1_0','lam_m1_1','mu1_m1','sigma1_m1','mu2_m1','sigma2_m1','mmin_m1','delta_m1','lamb','beta']; LO=np.array([-4,-4,20,0,0,5,.2,25,1,3,.2,0,-3.]); HI=np.array([12,14,55,1,1,12,8,45,12,8,9,6,6.])
def todict(X):
    d={k:X[:,i] for i,k in enumerate(PN)}; d['mmax_m1']=np.full(len(X),300.)
    for k in list(d):
        if k.endswith('_m1'): d[k[:-3]+'_m2']=d[k]
    d['lam_m2_0'],d['lam_m2_1']=d['lam_m1_0'],d['lam_m1_1']; d['delta_m1']=d['delta_m1']; d['delta_m2']=d['delta_m1']; return d
def lp(X,free):
    ok=((X>LO)&(X<HI)).all(1)&(X[:,3]+X[:,4]<1); o=np.full(len(X),-np.inf); 
    if ok.any():
        J,_,v=score('pair',todict(X[ok]),range(int(ok.sum())),Do,Io); J=np.where((v<8)&np.isfinite(J),J,-np.inf); o[ok]=J
    return o
for free in (False,True):
    t=time.time(); x0=np.array([1.5,4.5,36,.4,.5,9.7,.8,33,4,5,4,3.,0.]); s0=np.array([.5,.8,3,.08,.08,.2,.2,1.5,1,.4,.8,.4,.5]); X=x0+s0*rng.normal(size=(NW,13)); 
    if not free: X[:,12]=0.
    X=np.clip(X,LO+1e-3,HI-1e-3); X[:,4]=np.minimum(X[:,4],.98-X[:,3]); L=lp(X,free); nd=13 if free else 12; keep=[]; acc=0
    for s in range(NSTEP):
        for h in (0,1):
            a=np.arange(h,NW,2); b=np.arange(1-h,NW,2); z=(rng.random(len(a))+1)**2/2; Y=X[rng.choice(b,len(a))]; Y=Y+z[:,None]*(X[a]-Y); l=lp(Y,free); g=np.log(rng.random(len(a)))<(nd-1)*np.log(z)+l-L[a]; X[a[g]],L[a[g]]=Y[g],l[g]; acc+=g.mean()/2
        if s>=NSTEP*.4 and s%4==0: keep.append(X.copy())
        if s%100==99: print(free,s+1,'acc %.2f'%(acc/(s+1)),'max lnL %.1f med %.1f'%(L.max(),np.median(L)),'%.0f s'%(time.time()-t),flush=True)
    K=np.concatenate(keep); np.save(S_+f'ordered_{"q" if free else "pure"}.npy',K); print('posterior','free q power' if free else 'pure ordering',', '.join('%s %.2f(%.2f,%.2f)'%(k,*np.percentile(K[:,i],[50,5,95])) for i,k in enumerate(PN)),flush=True)
Tn=events(NEWC); Xn=[samples(n,p,rng) for n,p,c in Tn]; tm=np.array([p['mass_1_source']['best'] for n,p,c in Tn]); Ic=Inj(T0,9e9,cut=28.); Ia=Inj(T0,9e9); Iall=Inj(T0,9e9,m2min=5.); D28=Dat([xx(x) for x,t in zip(Xn,tm) if t>=28]); D44=Dat([xx(x) for x,t in zip(Xn,tm) if t>=44]); Da=Dat([xx(x) for x in Xn]); C=Cond(Ia)
kd,d=load('nogap',40); h=np.mean([ (lambda L:np.interp(C.g1,GR,L[0]/np.maximum(normtab(L[1],L[2]),1e-30))*C.nt(L[1],L[2]))(laws(kd,d,k)) for k in range(40)],0); R={}
for n in ('nogap','gap','pairing','LVK_broken','pure','q'):
    if n in FIT: kd,d=load(n,2500)
    else: K=np.load(S_+f'ordered_{n}.npy'); K=K[np.random.default_rng(3).permutation(len(K))[:2500]]; kd,d='pair',todict(K)
    m=len(d['beta']); a,_,_=score(kd,d,range(m),D28,Ic); b,_=scoreC(kd,d,range(m),D44,C,h); e,_,_=score(kd,d,range(m),Da,Iall); R[n]=np.array([lme(e),lme(a),lme(b)]); print(n,m,'all %.2f (ess %.0f) >=28 %.2f (ess %.0f) cond>=44 %.2f (ess %.0f)'%(R[n][0],ess(e),R[n][1],ess(a),R[n][2],ess(b)),flush=True)
print('RESULT zone against (all, >=28, cond >=44):',{n:np.round(R['gap']-R[n],2).tolist() for n in R if n!='gap'})
