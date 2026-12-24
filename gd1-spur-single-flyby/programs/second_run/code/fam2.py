"""RULE2, part 3: which single flybys make the seen gap and spur (positions only), and what do they predict? Independent draws with weights (no Markov chain): stage 1 from the prior, stage 2 around the hits, weights by the balance rule.
fam2.py GALAXY SEED N1 N2"""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np; from gal2 import *
lo=np.array([.1,-200,-200,-600,-600,5.5,0.,-4.]); hi=np.array([1.5,200,200,600,600,9.,3.,4.])   # T Gyr, bx, by pc, vx, vy km/s, logM, log rs pc, shift Myr: flat, as in the first version
SX=np.array([-35.,-33.,-31.,-29.5]); SY=np.array([.5,.75,1.05,1.2]); AT=np.array([-34.5,-31.5,-28.5,-33.7,-30.])   # picture as in the first version (from DR3 positions, before any DR4 motion)
def allowed(X):
    b=np.hypot(X[:,1],X[:,2]); V=np.hypot(X[:,3],X[:,4]); rs=10**X[:,6]; k=2*4.3009e-3*10**X[:,5]*(b+.3*rs)/(np.hypot(V,220)*(b+rs)**2); return ((X>lo)&(X<hi)).all(1)&(k>.4)&(k<150)&(V>10)
def score(s,tr):
    p=s[0]; ref=np.array([np.interp(p,tr[0],tr[j]) for j in range(1,6)]); D=s[1:]-ref; d2=D[0]; n=len(p); out=np.full(4+5*3+2,np.nan)
    h=np.histogram(p[np.abs(d2)<.35],np.arange(-60,-19,2.))[0]; base=max(np.median(np.r_[h[:6],h[15:20]]),1); hole=h[9:11].mean()/base; side=np.r_[h[4:7],h[13:16]]/base
    L=-.5*((hole-.35)/.15)**2-.5*(np.clip(.8-side,0,None)**2/.04).sum(); L-=.5*(((p<-44)&(p>-58)&(np.abs(d2)>.6)).sum()/2.)**2+.5*(((d2<-.6)&(p>-44)&(p<-24)).sum()/2.)**2
    k=(d2>.2)&(p>-38)&(p<-22)
    if k.sum()<6: return L-60-10*(6-k.sum()),out
    q=np.argsort(p[k]); ps=p[k][q]; Q=D[:,k][:,q]
    def at(a,w=1.):   # mean over the model stars of the spur within 1 deg, as a survey would see it; nearest star if none
        o=[]
        for x in a:
            j=np.abs(ps-x)<w; j=j if j.any() else np.abs(ps-x)==np.abs(ps-x).min(); o.append(Q[:,j].mean(1))
        return np.array(o).T
    y=at(SX)[0]; L-=.5*(((y-SY)/.15)**2).sum()+.5*(np.clip(-30.5-ps[-1],0,None)/.5)**2+.5*(np.clip(ps[0]+34.5,0,None)/.5)**2
    A=at(AT); out=np.r_[hole,ps[0],ps[-1],k.sum(),A[2],A[1],A[3]*1e0,A[4][3],A[0][1]]; return L,out   # along(5 places), dist(5), across(5), dVr(-33.7), height
def run(F,w0,pot,tr,X):
    L=np.full(len(X),-np.inf); O=np.full((len(X),21),np.nan)
    for i in np.where(allowed(X))[0]:
        s,e,r=flyby(F,w0,pot,X[i]); 
        if np.isfinite(s).all(): L[i],O[i]=score(s,tr)
    return L,O
if __name__=='__main__':
    gal,seed,N1,N2=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); rng=np.random.default_rng(1000+seed); F,w0,pot=galaxy(gal); tr=track(F,w0,pot); t0=time.time(); f=H+f'/data/fam2_{gal}_{seed}.npz'; print('START',gal,seed,time.ctime(),flush=True)
    X1=rng.uniform(lo,hi,(N1,8)); L1,O1=[],[]
    for a in np.array_split(X1,20): l,o=run(F,w0,pot,tr,a); L1.append(l); O1.append(o); print('stage 1',sum(map(len,L1)),'best %.1f'%max(x.max() for x in L1),'hits lnL>-10:',sum((x>-10).sum() for x in L1),int(time.time()-t0),'s',flush=True)
    L1,O1=np.concatenate(L1),np.concatenate(O1)
    # stage 2: gaussians around the best 150 of stage 1 (tempered), 15 per cent prior kept
    vol=np.prod(hi-lo); g=np.argsort(-L1)[:200]; w=np.exp((L1[g]-L1[g].max())/8.); w/=w.sum(); S=np.array([.03,6,6,25,25,.12,.2,.35]); cs=[(X1[g],w,S)]; X,L,O=X1,L1,O1.astype('f4')
    def dens(X,c):
        m,w,S=c; q=np.zeros(len(X)); nn=1/np.prod(S)/(2*np.pi)**4
        for i in range(0,len(X),2000): z=(X[i:i+2000,None]-m[None])/S; q[i:i+2000]=(np.exp(-.5*(z*z).sum(2))*w).sum(1)*nn
        return q
    fin=np.isfinite(L); X,L,O=X[fin],L[fin],O[fin]; num=np.full(len(X),N1/vol); n=N2//8; tot=N1; old=[]
    for it in range(8):
        c=cs[-1]; u=rng.random(n)<.15; Y=c[0][rng.choice(len(c[0]),n,p=c[1])]+rng.normal(0,1,(n,8))*c[2]; Y[u]=rng.uniform(lo,hi,(u.sum(),8)); l,o=run(F,w0,pot,tr,Y); k=np.isfinite(l); Y,l,o=Y[k],l[k],o[k].astype('f4')
        num+=n*(.15/vol+.85*dens(X,c)); old.append(c); nq=N1/vol+sum(n*(.15/vol+.85*dens(Y,a)) for a in old); X,L,O,num=np.r_[X,Y],np.r_[L,l],np.r_[O,o],np.r_[num,nq]; tot+=n
        W=np.exp(L-L.max())/num; ess=W.sum()**2/(W**2).sum(); print('stage 2 step',it+1,'n',tot,'ESS %.0f'%ess,'best %.1f'%L.max(),'largest single share %.3f'%(W.max()/W.sum()),int(time.time()-t0),'s',flush=True); a=W**.5; j=rng.choice(len(X),300,p=a/a.sum()); cs.append((X[j],np.full(300,1/300),S*(.7 if it<3 else .5)))
    k=W>W.max()*1e-9; np.savez_compressed(f,X=X[k],L=L[k],O=O[k],W=W[k],ess=ess,n=tot); print('RESULT',gal,seed,'n',tot,'ESS %.0f'%ess,time.ctime())
