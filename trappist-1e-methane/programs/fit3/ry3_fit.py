"""Referee's third light-curve program for TRAPPIST-1 e and b (RULE3.md). Own transit integral, power-2 limb darkening, one light curve per gas, exponential red noise. Shares nothing with rocky_lc / rocky_second but the 30 s series and the template table."""
import numpy as np,glob,re,sys,json,os
from scipy.linalg import cho_factor,cho_solve,cholesky,solve_triangular
R0=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; C2=R0+'check2/'
PL={1:(.08590,1.510826,20.843,.095),2:(.08440,2.421937,28.549,.109),3:(.06063,4.049219,40.216,.063),4:(.07079,6.101013,52.855,.191),5:(.08040,9.207540,69.543,.312),6:(.08692,12.352446,84.591,.379),7:(.05809,18.772866,111.817,.378)}
VIS=['01331001','01331002','01331003','01331104','06456001','06456003','06456015','06456004','06456005','06456002','09256006','09256008','09256009','09256007','09256010','09256011','12492001','09256012','09256013']
AG=np.array([[float(x) for x in l.split()[:3]] for l in open(R0+'data/agol/dbf1.txt') if re.match(r'^\d\.0 ',l)])
xg,wg=np.polynomial.legendre.leggauss(60); RHO=np.sqrt((xg+1)/2); WR=wg/2; PHI=(np.arange(180)+.5)*np.pi/180
ZG=np.r_[np.linspace(0,.85,60)[:-1],np.linspace(.85,1.1,260)]
_cache={}
def table(pl,c,a):
    key=(pl,round(c,6),round(a,6))
    if key not in _cache:
        k=PL[pl][0]; x=k*RHO[:,None]*np.cos(PHI); y=k*RHO[:,None]*np.sin(PHI); out=np.zeros(len(ZG))
        for i,z in enumerate(ZG):
            r2=(z+x)**2+y**2; mu=np.sqrt(np.clip(1-r2,0,None)); I=np.where(r2<1,1-c*(1-mu**a),0.); out[i]=(I.mean(1)*WR).sum()
        _cache[key]=out/(1-c*a/(a+2))      # star's mean brightness of the power-2 law; result = lost light / k^2
    return _cache[key]
def sh(t,pl,t0,c,a,w=30.):
    k,P,ar,b=PL[pl]; o=0
    for s in (-1/3,0,1/3):
        ph=2*np.pi*(t+s*w/86400-t0)/P; z=np.where(np.cos(ph)>0,np.sqrt((ar*np.sin(ph))**2+(b*np.cos(ph))**2),9.); o=o+np.interp(z,ZG,table(pl,c,a),right=0)/3
    return o
def load(v,inj=None,ld=None,src=None):
    fs=sorted(glob.glob((src or R0+'data/lc/')+f'jw{v}001_*.npz')); Z=[np.load(f) for f in fs]; t=np.concatenate([z['t'] for z in Z]); o=np.argsort(t); t=t[o]-49999.5; F=np.concatenate([z['F'] for z in Z])[o]; N=np.median(np.concatenate([z['N'] for z in Z]),0); ed=Z[0]['ed']
    i0=int(np.argmin(abs(ed-1.65))); G=F[:,i0:i0+70]*N[i0:i0+70]; f=G[:,0::2]+G[:,1::2]; ha=F[:,-1]
    tr=[(int(p),c) for p,_,c in AG if t[0]-.05<c<t[-1]+.05]; g=np.where(np.diff(t)*86400>90)[0]
    lo=t[0]; hi=t[-1]
    if len(g):   # keep the exposure with e in it
        te=[c for p,c in tr if p==4][0]; hi,lo=(t[g[0]],lo) if te<t[g[0]] else (hi,t[g[0]+1])
    m=[c for p,c in tr if p in(1,4)]; q=(t>=max(lo+15/1440,min(m)-2/24-28/1440))&(t<=min(hi,max(m)+2/24+28/1440)); t,f,ha=t[q],f[q],ha[q]
    tr=[(p,c) for p,c in tr if (abs(t-c)<np.interp(p,range(1,8),[36,42,49,56,63,68,76])/2880).sum()>6]
    if inj is not None:
        te=ld['T0'][[p for p,_ in tr].index(4)]; f=f*(1-inj[None]*1e-6*sh(t,4,te,ld['c'],ld['a'])[:,None])
    return dict(v=v,t=t,f=f,ha=ha,pl=[p for p,_ in tr],T0=[c for _,c in tr],TF=[c for _,c in tr])
def binm(x,n): m=len(x)//n; return x[:m*n].reshape((m,n)+x.shape[1:]).mean(1)
def flares(t,ha):
    x=np.log(ha); n=len(x); h=np.array([np.median(x[max(0,i-90):i+91]) for i in range(n)]); d=x-h; s3=np.convolve(d,np.ones(6),'same')/np.convolve(np.ones(n),np.ones(6),'same'); sg=1.4826*np.median(abs(np.diff(x)-np.median(np.diff(x))))/2**.5/6**.5; sg=max(sg,1.4826*np.median(abs(s3-np.median(s3)))); bad=np.zeros(n,bool); i=0
    while i<n:
        if s3[i]>5*sg:
            j=i
            while j<n-6 and not (s3[j:j+6]<1.5*sg).all(): j+=1
            bad[max(0,i-4):min(n,j+10)]=True; i=j+1
        else: i+=1
    return bad,d
def matern(t,s,r): x=np.abs(t[:,None]-t[None])*3**.5/r; return s*s*(1+x)*np.exp(-x)
def white(d,c,a,bad,dld=False):
    t=binm(d['t'],2); y=binm(np.log(d['f'].sum(1)),2); y=(y-np.median(y))*1e6; ok=binm(bad.astype(float),2)==0; T0=list(d['T0']); D=[PL[p][0]**2 for p in d['pl']]; tau=(t-t.mean())*24; S=lambda p,q,cc=c,aa=a: binm(sh(d['t'],p,q,cc,aa),2); par=np.array([200.,20/1440,150.])
    if not d.get('scan'):   # repair of 24 Dec 11:0x, after the first run: coarse search of the times (visit 9256-012 had started d and h minutes off); white light only
        for rnd in range(3):
            for k,p in enumerate(d['pl']):
                lim=6 if p in(1,4) else 14; best=(9e99,0)
                for off in np.arange(-lim,lim+.1,1.) if rnd<2 else np.arange(-1,1.1,.25):
                    TT=[q+(off/1440 if j==k else 0) for j,q in enumerate(T0)]; X=np.array([np.ones(len(t)),tau,tau**2]+[-S(p2,q) for p2,q in zip(d['pl'],TT)]).T; u=np.linalg.lstsq(X[ok],y[ok],rcond=None)[0]; rr=y[ok]-X[ok]@u; rr=np.clip(rr,*np.percentile(rr,[3,97])); best=min(best,(rr@rr,off))
                T0[k]+=best[1]/1440
        D=[min(max(x/1e6,.6*PL[p][0]**2),1.4*PL[p][0]**2) for x,p in zip(u[3:],d['pl'])]; d['scan']=True
    y1=y.copy(); mod=np.zeros(len(t))
    for it in range(6):
        X=[np.ones(len(t)),tau]; m0=np.zeros(len(t)); 
        for p,q,dd in zip(d['pl'],T0,D):
            s=S(p,q); m0=m0+np.log1p(-dd*s)*1e6; X+=[-s*1e6/(1-dd*s),-dd*1e6*(S(p,q+2e-5)-S(p,q-2e-5))/4e-5]
        if dld: X+=[sum(-dd*1e6*(S(p,q,c+.01)-S(p,q,c-.01))/.02 for p,q,dd in zip(d['pl'],T0,D)),sum(-dd*1e6*(S(p,q,c,a+.01)-S(p,q,c,a-.01))/.02 for p,q,dd in zip(d['pl'],T0,D))]
        X=np.array(X).T; r=y-m0
        def nll(q):
            K=matern(t[ok],q[0],q[1])+q[2]**2*np.eye(ok.sum()); L=cholesky(K,lower=True); A=solve_triangular(L,np.c_[X[ok],r[ok]],lower=True); M=A[:,:-1]; b=A[:,-1]; Q=M.T@M; u=np.linalg.solve(Q,M.T@b); return .5*((b-M@u)**2).sum()+np.log(np.diag(L)).sum()+.5*np.linalg.slogdet(Q)[1],u,Q
        if it in(1,3):
            best=min(((nll((s,rr/1440,w))[0],(s,rr/1440,w)) for s in (1,60,120,250,500,1000) for rr in (6,15,40,120) for w in np.array([.6,.8,1.,1.3])*np.std(np.diff(y[ok]))/2**.5)); par=best[1]
        _,u,Q=nll(par); 
        for k in range(len(T0)): T0[k]+=np.clip(u[3+2*k],-.004,.004); D[k]+=np.clip(u[2+2*k],-.002,.002)
    E=np.sqrt(np.diag(np.linalg.inv(Q))); nt=len(T0); res=(y-m0-X[:,:2]@u[:2]); return dict(T0=T0,D=D,eT=E[3:3+2*nt:2]*86400,eD=E[2:2+2*nt:2]*1e6,par=par,res=res,tb=t,ld=u[-2:] if dld else None,Qld=np.linalg.inv(np.linalg.inv(Q)[-2:,-2:]) if dld else None)
def prepare(c0=.35,a0=.6,inj=None,ldpass=2,ldin=None,vis=VIS,src=None):
    V=[];c,a=c0,a0
    if ldin: c,a=ldin['c'],ldin['a']; ldpass=0
    raw=[load(v,src=src) for v in vis]; B=[flares(d['t'],d['ha']) for d in raw]
    for k in range(ldpass):
        W=[white(d,c,a,b[0],True) for d,b in zip(raw,B)]; Q=sum(w['Qld'] for w in W); x=np.linalg.solve(Q,sum(w['Qld']@w['ld'] for w in W)); c+=np.clip(x[0],-.2,.2); a+=np.clip(x[1],-.25,.25); c=min(max(c,.05),.95); a=min(max(a,.1),2.)
        for d,w in zip(raw,W): d['T0']=w['T0']
    for d,b in zip(raw,B):
        w=white(d,c,a,b[0]); d['T0']=w['T0']; d['D']=w['D']; d['w']=w; d['bad'],d['hx']=b
        if inj is not None: d['f']=load(d['v'],inj,dict(T0=w['T0'],c=c,a=a),src)['f']
        lt=sum(np.log1p(-D*sh(d['t'],p,q,c,a)) for p,q,D in zip(d['pl'],d['T0'],d['D'])); y=np.log(d['f'])-np.log(d['f'].sum(1))[:,None]+lt[:,None]; d['y']=binm(y-np.median(y,0),4)*1e6; d['tb']=binm(d['t'],4); d['okb']=binm(d['bad'].astype(float),4)==0; d['hb']=binm(d['hx'],4)*1e2
        for_t=lambda p,q,cc,aa: binm(sh(d['t'],p,q,cc,aa),4); d['S']=[for_t(p,q,c,a)/(1-D*for_t(p,q,c,a)) for p,q,D in zip(d['pl'],d['T0'],d['D'])]
        d['L1']=sum(D/.005*(for_t(p,q,c+.02,a)-for_t(p,q,c-.02,a))/.04 for p,q,D in zip(d['pl'],d['T0'],d['D'])); d['L2']=sum(D/.005*(for_t(p,q,c,a+.03)-for_t(p,q,c,a-.03))/.06 for p,q,D in zip(d['pl'],d['T0'],d['D']))
        n5=5; r=w['res']; tb=w['tb']; intr=np.zeros(len(tb),bool)
        for p,q in zip(d['pl'],d['T0']):
            if p in(1,4): intr|=binm(sh(d['t'],p,q,c,a),2)>.9
        r5=np.convolve(r,np.ones(n5)/n5,'same'); out=(~intr)&(binm(d['bad'].astype(float),2)==0); s5=1.4826*np.median(abs(r5[out]-np.median(r5[out]))); sp=(r5-np.median(r5[intr])>4*s5)&intr; sp=np.convolve(sp,np.ones(5),'same')>0; d['spot']=np.interp(d['tb'],tb,sp.astype(float))>.25; V.append(d)
    return V,dict(c=c,a=a)
def noise(t,X,y,red=True):
    n=len(y); 
    if not red: return None
    best=(9e99,None); dt=abs(t[:,None]-t[None]); 
    for tau in (6.,15.,40.,120.):
        E=np.exp(-dt*1440/tau)
        for q in ((0.,) if tau==6. else ())+(.03,.1,.3,1.,3.):
            K=np.eye(n)+q*E; L=cholesky(K,lower=True); M=solve_triangular(L,np.c_[X,y],lower=True); b=M[:,-1]; M=M[:,:-1]; Q=M.T@M; u=np.linalg.solve(Q,M.T@b); s2=((b-M@u)**2).sum()/(n-X.shape[1]); f=.5*(n-X.shape[1])*np.log(s2)+np.log(np.diag(L)).sum()+.5*np.linalg.slogdet(Q)[1]
            if f<best[0]: best=(f,(tau,q,s2,L))
    return best[1]
def depths(V,Y,opt='main',empties=False):
    """Y: list per visit of one series (ppm or A units). returns labels, values, covariance (LD shared, free), noise pars, z of fake transits"""
    lab=[];A=[];blocks=[];zs=[];par=[]; NN=sum(sum(p in(1,4) for p in d['pl']) for d in V); n=NN+2; H=np.zeros((n,n)); g=np.zeros(n); k=0
    for d,y in zip(V,Y):
        t=d['tb']; ok=np.ones(len(t),bool) if opt=='v1' else d['okb'].copy()
        if opt=='v7': ok&=~d['spot']
        tau=(t-t.mean())*24; X=[np.ones(len(t)),tau]
        if opt=='v2': X.append(tau**2)
        if opt=='v1': X.append(d['hb'])
        if opt=='v6':
            near=np.zeros(len(t),bool); X=[]
            for p,q in zip(d['pl'],d['T0']):
                if p in(1,4): near|=abs(t-q)*1440<75+28
            ok&=near; seg=np.cumsum(np.r_[0,(np.diff(np.where(ok)[0])>8)]); lbl=np.full(len(t),-1); lbl[ok]=seg
            for j in range(seg.max()+1): X+=[(lbl==j)*1.,(lbl==j)*tau]
            X=[x for x in X if (x[ok]!=0).sum()>4]
        M=[]
        for p,s in zip(d['pl'],d['S']):
            if p in(1,4): M.append(-s); lab.append((d['v'],p))
            elif abs(s[ok]).sum()>.5: X.append(-s)
        nm=len(M); M+=[-d['L1'],-d['L2']]; M=np.array(M).T; X=np.array(X).T; X=X/np.maximum(np.sqrt((X**2).mean(0)),1e-12); yy=y[ok]; r=yy-np.median(yy); c=abs(r-np.array([np.median(r[max(0,i-7):i+8]) for i in range(len(r))]))<5*1.4826*np.median(abs(np.diff(r)))/2**.5; idx=np.where(ok)[0][c]; ty,Xy,My,yy=t[idx],X[idx],M[idx],y[idx]
        P=np.c_[Xy,My[:,:nm]]; nz=noise(ty,P,yy,opt!='v6')
        if nz is None: L=np.eye(len(yy)); u=np.linalg.lstsq(P,yy,rcond=None)[0]; s2=((yy-P@u)**2).sum()/(len(yy)-P.shape[1]); nz=(0,0,s2,L)
        tau_,q_,s2,L=nz; par.append((tau_,q_,s2**.5)); Z=solve_triangular(L,np.c_[Xy,My,yy],lower=True)/s2**.5; Xw=Z[:,:Xy.shape[1]]; Mw=Z[:,Xy.shape[1]:-1]; yw=Z[:,-1]; Qx,_=np.linalg.qr(Xw); Mw=Mw-Qx@(Qx.T@Mw); yw=yw-Qx@(Qx.T@yw); ix=list(range(k,k+nm))+[NN,NN+1]; H[np.ix_(ix,ix)]+=Mw.T@Mw; g[ix]+=Mw.T@yw
        blocks.append((ix,Mw,yw,Qx,L,s2,ty)); k+=nm
    H[NN,NN]+=1e-9; H[NN+1,NN+1]+=1e-9; C=np.linalg.inv(H); x=C@g
    if empties:
        for d,(ix,Mw,yw,Qx,L,s2,ty) in zip(V,blocks):
            r=yw-Mw@x[ix]; G=np.c_[Qx,Mw]; Qg,_=np.linalg.qr(G)
            for t0 in np.arange(ty[0]+28/1440+20/1440,ty[-1]-48/1440,10/1440):
                if any(abs(t0-q)*1440<56 for q in d['T0']): continue
                s=-np.interp(abs(ty-t0)*1440,[0,23.8,27.9],[1.06,1.02,0.]); 
                if (s<-.5).sum()<18: continue
                s=solve_triangular(L,s,lower=True)/s2**.5; s=s-Qg@(Qg.T@s); i=s@s; zs.append((d['v'],float(s@r/i**.5),float(i**-.5)))
    return lab,x[:NN],C[:NN,:NN],par,zs,(x[NN:],np.sqrt(np.diag(C)[NN:]))
def weights(T,WL,sig,others=(),deg=2):
    l=np.log(WL); l=l-l.mean(); G=np.array([T]+[l**k for k in range(deg+1)]+list(others)).T; Vi=1/(sig**2+50.**2); return Vi*(G@np.linalg.solve(G.T@(G*Vi[:,None]),np.eye(G.shape[1])[0]))
def bandw(T,WL,which):
    e=.001; b=lambda a,c:(WL>a-e)&(WL<c+e)
    I,O=(b(3.2,3.6),b(3.,3.)|b(3.9,4.1)) if which=='CH4' else (b(4.2,4.4),b(3.9,4.)|b(4.7,4.9)); w=I/I.sum()-O/O.sum(); return w/(w@T)
