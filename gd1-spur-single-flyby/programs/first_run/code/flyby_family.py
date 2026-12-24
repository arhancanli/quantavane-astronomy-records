"""Fast version of darklump_mcmc.py (same physics, same picture likelihood; many flybys at once, stars only +-13 Myr around the impact point).
mode picture: positions only. mode motion: picture + the measured DR4 offsets of the spur (three pieces) + |dVr| from Bonaca+2020 (0 +- 1 km/s at phi1=-33.7)."""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, dl_model as D
lo_=np.array([.1,-200,-200,-600,-600,5.5,0.,25.]); hi_=np.array([1.5,200,200,600,600,9.,3.,33.]); SX=np.array([-35.,-33.,-31.,-29.5]); SY=np.array([.5,.75,1.05,1.2])  # same as darklump_mcmc.py
H=D.H; KMS=D.KMS; VC=D.VC; NS=300; HALF=13.
def acc(x): return -VC**2*x/(x*x).sum(-1,keepdims=True)
def leap(x,v,dt,n):
    v=v+.5*dt*acc(x)
    for _ in range(n-1): x=x+dt*v; v=v+dt*acc(x)
    x=x+dt*v; return x,v+.5*dt*acc(x)
def batch(Y):
    """Y rows: T Gyr,bx,by,vx,vy,logM,logrs,Tgap -> frames (n,NS) and energy change"""
    n=len(Y); T=Y[:,0]*1e3; s=lambda a:a[:,None,None]; x,v=D.to_gal(*D.ORB); x=np.repeat(x[None,None],n,0); v=np.repeat(v[None,None],n,0)
    x,v=leap(x,v,s(-(T-Y[:,7])/900),900); xg,vg=x[:,0].copy(),v[:,0].copy()            # impact point: the orbit end minus T plus Tgap
    k=NS//2; dt=HALF/k; X=np.empty((n,NS,3)); V=np.empty((n,NS,3)); a,b=x,v
    for i in range(k): a,b=leap(a,b,-dt,1); X[:,k-1-i]=a[:,0]; V[:,k-1-i]=b[:,0]
    a,b=x,v; X[:,k]=x[:,0]; V[:,k]=v[:,0]
    for i in range(1,NS-k): a,b=leap(a,b,dt,1); X[:,k+i]=a[:,0]; V[:,k+i]=b[:,0]
    bi=np.stack([vg[:,2],0*vg[:,0],-vg[:,0]],1); bj=np.cross(vg,bi); nn=lambda a:a/np.linalg.norm(a,axis=1,keepdims=True); bi,bj=nn(bi),nn(bj); B=1e-3*(Y[:,1:2]*bi+Y[:,2:3]*bj); vi=nn(np.cross(vg,B)); vj=nn(np.cross(B,vi))
    xs=(xg+B)[:,None]; vs=(KMS*(Y[:,3:4]*vi+Y[:,4:5]*vj))[:,None]; dtf=.1; m=100; xs,vs=leap(xs,vs,-dtf,m); X,V=leap(X,V,-dtf,m); gm=s(D.G*10**Y[:,5]); rs=s(10**Y[:,6]*1e-3)
    en=lambda X,V: .5*(V*V).sum(-1)+.5*VC**2*np.log((X*X).sum(-1)); E0=en(X,V)
    def A(X,p): d=X-p; r=np.sqrt((d*d).sum(-1,keepdims=True)); return acc(X)-gm*d/(r*(r+rs)**2)
    V=V+.5*dtf*A(X,xs); vs=vs+.5*dtf*acc(xs)
    for _ in range(2*m): X=X+dtf*V; xs=xs+dtf*vs; V=V+dtf*A(X,xs); vs=vs+dtf*acc(xs)
    V=V-.5*dtf*A(X,xs); dE=en(X,V)-E0; X,V=leap(X,V,s((T-10)/900),900); g=D.to_gd1(X.reshape(-1,3),V.reshape(-1,3)); return [c.reshape(n,NS) for c in g],dE
def off(g,dE):
    n=len(dE); h=n//2; e=np.abs(dE); i1=np.where(e[:h]>np.percentile(e[:h],94))[0]; i2=np.where(e[h:]>np.percentile(e[h:],85))[0]; lo=np.zeros(n,bool); lo[i1[0]:i2[-1]+h]=True; s=np.argsort(g[0][~lo]); return lo,[c-np.interp(g[0],g[0][~lo][s],c[~lo][s]) for c in g[1:]]
def score(g,dE,mode):
    B=np.full(14,np.nan); l,o=off(g,dE); p,d2=g[0],o[0]
    if not np.isfinite(d2).all(): return -1e6,B
    h=np.histogram(p[np.abs(d2)<.35],np.arange(-60,-19,2.))[0]; base=max(np.median(np.r_[h[:6],h[15:20]]),1); hole=h[9:11].mean()/base; side=np.r_[h[4:7],h[13:16]]/base
    L=-.5*((hole-.35)/.15)**2-.5*(np.clip(.8-side,0,None)**2/.2**2).sum(); far=l&(p<-44)&(np.abs(d2)>.6); L-=.5*(far.sum()/2.)**2
    sel=l&(d2>.15)&(p>-37.5)&(p<-26)
    if sel.sum()<4: return L-60-20*abs(sel.sum()-4),B
    q=np.argsort(p[sel]); ps=p[sel][q]; y=np.interp(SX,ps,d2[sel][q]); L-=.5*(((y-SY)/.15)**2).sum()+.5*(np.clip(-30.5-ps[-1],0,None)/.5)**2+.5*(np.clip(ps[0]+34.5,0,None)/.5)**2
    f=lambda c,a: np.interp(a,ps,c[sel][q]); m1=[f(o[2],a) for a in(-34.5,-31.5,-28.5)]; m2=np.mean([f(o[3],a) for a in(-34.5,-31.5,-28.5)]); vr=f(o[4],-33.7); chi=((m1[0]-.068)/.063)**2+((m1[1]+.027)/.034)**2+((m1[2]-.047)/.062)**2+((m2-.008)/.021)**2+vr**2
    B=np.array([hole,ps[0],ps[-1],f(d2,-33),f(o[1],-33)*1e3,*m1,m2,vr,chi,np.mean(o[2][sel]),f(o[2],-33),L]); return (L-.5*chi if mode=='motion' else L),B
def lnps(Y,mode):
    n=len(Y); L=np.full(n,-np.inf); B=np.full((n,14),np.nan); b=np.hypot(Y[:,1],Y[:,2]); vn=np.hypot(Y[:,3],Y[:,4]); k=2*4.3009e-3*10**Y[:,5]*b/(np.hypot(vn,220)*(b+10**Y[:,6])**2); ok=((Y>lo_)&(Y<hi_)).all(1)&(k>.3)&(k<150)&(vn>10); j=np.where(ok)[0]
    if len(j):
        g,dE=batch(Y[j])
        for a,i in enumerate(j): L[i],B[i]=score([c[a] for c in g],dE[a],mode)
    return L,B
if __name__=='__main__':
    mode,seed,nst=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); rng=np.random.default_rng(seed); nw=60; t0=time.time(); A=[]
    for r in range(16):   # start: best of 960 random flybys around moderate kicks
        Y=rng.uniform(lo_,hi_,(60,8)); Y[:,0]=rng.uniform(.15,1.4,60); Y[:,1:3]*=.35; Y[:,6]=rng.uniform(0,2.2,60); Y[:,7]=rng.uniform(28,30.5,60); kk=10**rng.uniform(.2,1.4,60); b=np.hypot(Y[:,1],Y[:,2]); vn=np.hypot(Y[:,3],Y[:,4]); Y[:,5]=np.log10(kk*np.hypot(vn,220)*(b+10**Y[:,6])**2/b/8.6e-3); L,B=lnps(Y,mode); A+= [(L[i],Y[i],B[i]) for i in range(60) if np.isfinite(L[i])]
    A.sort(key=lambda a:-a[0]); A=A[:nw]; X=np.array([a[1] for a in A]); L=np.array([a[0] for a in A]); Bl=np.array([a[2] for a in A]); C=[]; print('START',mode,time.ctime(),'start lnp',L[[0,20,-1]].round(1),int(time.time()-t0),'s',flush=True)
    for it in range(nst):
        for half in(0,1):
            me=np.arange(half,nw,2); ot=np.arange(1-half,nw,2); n=len(me)
            if rng.random()<.5: z=(1+rng.random(n))**2/2; Y=X[rng.choice(ot,n)]; Y=Y+z[:,None]*(X[me]-Y); lq=7*np.log(z)
            else: j=np.array([rng.choice(ot,2,replace=False) for _ in me]); Y=X[me]+(X[j[:,0]]-X[j[:,1]])*(1. if rng.random()<.15 else .55)+rng.normal(0,1,(n,8))*np.array([.002,.3,.3,1,1,.005,.01,.02]); lq=0
            l,b=lnps(Y,mode); a=np.log(rng.random(n))<lq+l-L[me]; X[me[a]],L[me[a]],Bl[me[a]]=Y[a],l[a],b[a]
        C.append(np.c_[X,L,Bl].copy())
        if it%40==39: np.save(H+f'/data/family_{mode}_{seed}.npy',np.array(C)); print(it+1,'lnp 10/50/90/max',np.percentile(L,[10,50,90,100]).round(1),int(time.time()-t0),'s',flush=True)
    np.save(H+f'/data/family_{mode}_{seed}.npy',np.array(C)); print('RESULT',mode,'steps',len(C),'walkers',nw,time.ctime())
