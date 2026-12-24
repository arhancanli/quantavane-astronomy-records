"""All single flybys that make the SEEN picture (positions only: gap at -40, spur above the stream): stretch-move ensemble over time, closest distance, angles, speed, mass, radius, place.
Then: what do they predict for the motions of the spur? Written before the spur's DR4 motions were opened."""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, dl_model as D, glob
H=D.H; seed=int(sys.argv[1]); nst=int(sys.argv[2]); rng=np.random.default_rng(seed); out=H+f'/data/mcmc_{seed}.npy'
lo_=np.array([.1,-200,-200,-600,-600,5.5,0.,25.]); hi_=np.array([1.5,200,200,600,600,9.,3.,33.])  # T Gyr, bx, by pc, vx, vy km/s, logM, log rs pc, Tgap Myr
SX=np.array([-35.,-33.,-31.,-29.5]); SY=np.array([.5,.75,1.05,1.2])
def lnp(x):
    B=np.full(13,np.nan)
    if (x<lo_).any() or (x>hi_).any(): return -np.inf,B
    T,bx,by,vx,vy,lm,lr,tg=x; b=np.hypot(bx,by); vn=np.hypot(vx,vy); m,rs=10**lm,10**lr; k=2*4.3009e-3*m*b/(np.hypot(vn,220)*(b+rs)**2)
    if k<.3 or k>150 or vn<10: return -1e3-abs(np.log(k/5)),B
    g,dE=D.encounter(T*1e3,b,np.degrees(np.arctan2(by,bx)),vn,np.degrees(np.arctan2(vy,vx)),m,rs,Tgap=tg,N=560,Tenc=10.,dtf=.1,dtc=.5); l,o=D.offsets(g,dE); p,d2=g[0],o[0]
    if not np.isfinite(d2).all(): return -np.inf,B
    h=np.histogram(p[np.abs(d2)<.35],np.arange(-60,-19,2.))[0]; base=max(np.median(np.r_[h[:6],h[15:20]]),1); hole=h[9:11].mean()/base; side=np.r_[h[4:7],h[13:16]]/base
    L=-.5*((hole-.35)/.15)**2-.5*(np.clip(.8-side,0,None)**2/.2**2).sum()-.5*(np.clip(base-8-6,None,0)/2)**2
    far=l&(p<-44)&(np.abs(d2)>.6); L-=.5*(far.sum()/2.)**2          # nothing seen beside the stream on the other side of the gap
    sel=l&(d2>.15)&(p>-37.5)&(p<-26)
    if sel.sum()<4: return L-60-20*abs(sel.sum()-4),B
    q=np.argsort(p[sel]); ps=p[sel][q]; y=np.interp(SX,ps,d2[sel][q]); L-=.5*(((y-SY)/.15)**2).sum()+.5*(np.clip(-30.5-ps[-1],0,None)/.5)**2+.5*(np.clip(ps[0]+34.5,0,None)/.5)**2
    f=lambda c,a: np.interp(a,ps,c[sel][q]); return L,np.array([hole,ps[0],ps[-1],f(d2,-33),f(o[1],-33)*1e3,f(o[2],-34.5),f(o[2],-33),f(o[2],-31),f(o[3],-33),f(o[4],-33.7),np.mean(o[2][sel]),np.mean(o[3][sel]),np.mean(o[4][sel])])
if __name__=='__main__':
    nw=48; X=[]; t0=time.time()
    A=np.concatenate([np.load(f) for f in sorted(glob.glob(H+'/data/scan_*.npy'))]); A=A[np.argsort(A[:,9])][:160]; A=A[rng.permutation(len(A))]
    for a in A:
        ph,th=np.radians(a[2]),np.radians(a[4]); x=np.array([a[0]/1e3,a[1]*np.cos(ph),a[1]*np.sin(ph),a[3]*np.cos(th),a[3]*np.sin(th),np.log10(a[5]),np.log10(a[6]),a[7]]); x+=rng.normal(0,1,8)*np.array([.01,1,1,4,4,.02,.02,.1]); x=np.clip(x,lo_+1e-3,hi_-1e-3); X.append(x)
        if len(X)==nw-1: break
    ph,th=np.radians(-20),np.radians(170); X.append(np.array([.495,15*np.cos(ph),15*np.sin(ph),250*np.cos(th),250*np.sin(th),np.log10(5e6),1.,29.2])); X=np.array(X); r=[lnp(x) for x in X]; L=np.array([a[0] for a in r]); Bl=np.array([a[1] for a in r]); C=[]
    print('START',time.ctime(),'printed fiducial lnp',L[-1].round(1),Bl[-1].round(2),flush=True)
    for it in range(nst):
        for half in (0,1):
            me=np.arange(half,nw,2); ot=np.arange(1-half,nw,2)
            for i in me:
                if rng.random()<.8: z=(1+rng.random())**2/2; j=rng.choice(ot); y=X[j]+z*(X[i]-X[j]); lq=7*np.log(z)
                else: j,k=rng.choice(ot,2,replace=False); y=X[i]+(X[j]-X[k])*(1. if rng.random()<.1 else .8)+rng.normal(0,1e-3,8); lq=0
                a,b=lnp(y)
                if np.log(rng.random())<lq+a-L[i]: X[i],L[i],Bl[i]=y,a,b
        C.append(np.c_[X,L,Bl].copy())
        if it%25==24: np.save(out,np.array(C)); print(it+1,'median lnp %.1f'%np.median(L),'min',int(L.min()),int(time.time()-t0),'s',flush=True)
    np.save(out,np.array(C)); print('RESULT steps',len(C),'walkers',nw,time.ctime())
