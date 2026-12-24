"""Sample the published likelihood (positions only) with my integrator; every state keeps its predicted offsets at phi1=-33.7 and -30 (cuts of the 2020 code) and at -35,-33,-31.5,-31,-29.
args: potential setting (log19 | mod), seed, minutes"""
import sys,time; from r_like import *
name,seed,mins=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]); rng=np.random.default_rng(seed); AT=np.array([-35.,-33.7,-33.,-31.5,-30.,-29.]); N=1000; TS=56.; TG=(27.5,31)
if name=='log19': S=Sun(); w=tog(S,*ORB19); pot=LOG
else:
    z=np.load(C+'/orbit_%s.npz'%name); S=Sun(float(z['r0']),tuple(z['v']),float(z['z'])); w=tog(S,*z['orb']); pot=z['pot']; TS=68.; N=1214; TG=(32.,36.)
off0=0.
if name!='log19':  # the picture is compared in the same way, but relative to the model's own unperturbed track (the orbit was refitted, its height may differ by some 0.05 deg)
    pass
def ev(x):
    if not(0<x[0]<3 and x[3]**2+x[4]**2<500**2 and 0<x[6]<200 and 0<x[7]<TS and 4.5<x[5]<9.5 and abs(x[1])<300 and abs(x[2])<300): return -np.inf,None
    g,e,s=run(S,w,pot,x,N,TS,10.,.05,1.)
    if not np.isfinite(g[0]).all(): return -np.inf,None
    G=[np.repeat(c,2) for c in g]; E2=np.repeat(e,2)   # 2000 counts as in the published code
    l,c=lnp(G,E2)
    if not np.isfinite(l): return -np.inf,None
    o,top=offs(g,e,AT); r=np.sqrt((s[:3]**2).sum()); ek=.5*(s[3:]**2).sum(); return l,np.r_[o.ravel(),top,c,s]
if __name__=='__main__':
    t0=time.time(); nw=48; X=[];Lk=[];Bl=[]; n0=0
    while len(X)<nw:
        b=10**rng.uniform(.3,2); a=rng.uniform(0,6.283); v=rng.uniform(20,500); th=rng.uniform(0,6.283); rs=10**rng.uniform(-1,1.6); vr=np.hypot(v,230); kk=10**rng.uniform(.3,1.5); M=kk*vr*(b+rs)**2/b/8.6e-3; x=np.array([rng.uniform(.1,1.6),b*np.cos(a),b*np.sin(a),v*np.cos(th),v*np.sin(th),np.log10(M),rs,rng.uniform(*TG)]); n0+=1; l,B=ev(x)
        if np.isfinite(l) and l>-25: X.append(x);Lk.append(l);Bl.append(B)
        if n0%2000==0: print('start search',n0,len(X),int(time.time()-t0),'s',flush=True)
    X=np.array(X);Lk=np.array(Lk);Bl=np.array(Bl); print('START',name,seed,'tries',n0,'lnL',np.percentile(Lk,[0,50,100]).round(1),int(time.time()-t0),'s',flush=True); H=[]; it=0; acc=0; f=C+'/chain_%s_%d.npz'%(name,seed)
    while time.time()-t0<mins*60:
        it+=1
        for i in range(nw):
            j=rng.choice(nw,3,replace=False); j=j[j!=i][:2]; u=rng.random()
            if u<.5: zz=(1+rng.random())**2/2; Y=X[j[0]]+zz*(X[i]-X[j[0]]); lq=7*np.log(zz)
            else: Y=X[i]+(X[j[0]]-X[j[1]])*(1. if u>.92 else rng.choice([.2,.45,.6]))+rng.normal(0,1,8)*np.array([.0015,.2,.2,1,1,.004,.05,.03]); lq=0
            l,B=ev(Y)
            if np.log(rng.random())<lq+l-Lk[i]: X[i],Lk[i],Bl[i]=Y,l,B; acc+=1
        H.append(np.c_[X,Lk,Bl].copy())
        if it%25==0: np.savez(f,H=np.array(H),AT=AT); print(it,'lnL 10/50/90',np.percentile(Lk,[10,50,90]).round(1),'acc %.2f'%(acc/25/nw),int(time.time()-t0),'s',flush=True); acc=0
    np.savez(f,H=np.array(H),AT=AT); print('RESULT steps',it,'walkers',nw,name,seed)
