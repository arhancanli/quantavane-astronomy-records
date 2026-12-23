"""Second program, timing functions: phase dispersion minimisation in bins, Fourier template, season shifts by chi2 scan."""
import os,time,http.client,numpy as np
D=os.environ.get('WORK','./work/'); W=D+'out2/'
YR=365.25; T0=5927.5   # HJD-2450000 of 2012.0
ED=np.array([1529.5+YR*k for k in range(-4,30)])
conn=None; nbytes=0
def fetch(sub,s,i):
    global conn,nbytes
    p='/ogle/ogle4/OCVS/%s/ecl/phot_ogle%d/I/%s.dat'%(sub,s,i)
    for k in range(6):
        try:
            if conn is None: conn=http.client.HTTPSConnection('www.astrouw.edu.pl',timeout=60)
            conn.request('GET',p,headers={'User-Agent':'python-client','Connection':'keep-alive'}); r=conn.getresponse(); b=r.read(); nbytes+=len(b)
            if r.status==404: return None
            if r.status==200: return np.array(b.split(),float).reshape(-1,3)-np.array([2450000.,0,0])
        except (OSError,http.client.HTTPException): pass
        conn=None; time.sleep(3+4*k)
    raise RuntimeError('net')
def prep(a):
    """season medians out, bright outliers out (never the faint side: eclipses), errors floored"""
    a=a[np.argsort(a[:,0])]; t,m,e=a[:,0],a[:,1].copy(),np.hypot(a[:,2],0.004); s=np.searchsorted(ED,t)
    for k in np.unique(s): q=s==k; m[q]-=np.median(m[q])
    mad=1.4826*np.median(np.abs(m))+1e-3; ok=(m>-6*mad-0.05)&(e<6*np.median(e)); return t[ok],m[ok],e[ok],s[ok]
def pdm(t,m,w,f0,rel,nb=30,c=0.0,over=3.0,span=None):
    """max over f of explained variance, bins in phase of the ORBIT; c = fdot"""
    x=t-t.mean(); T=span or max(np.ptp(x),300.); df=1/(over*nb*T)*3; n=int(np.ceil(rel*f0/df)); fs=f0+df*np.arange(-n,n+1); q=0.5*c*x*x; wm=w*m; tot=(wm*m).sum(); out=np.empty(len(fs))
    for j,f in enumerate(fs):
        p=f*x+q; b=((p-np.floor(p))*nb).astype(np.int64); sw=np.bincount(b,w,nb+1); sm=np.bincount(b,wm,nb+1); out[j]=(sm*sm/np.maximum(sw,1e-9)).sum()
    out/=tot; i=int(out.argmax()); far=np.abs(fs-fs[i])>8/T/2; return fs[i],float(out[i]),float(out[far].max()) if far.any() else 0.0,x
def fourier(p,m,w,K):
    a=2*np.pi*np.outer(p,np.arange(1,K+1)); X=np.c_[np.ones(len(p)),np.cos(a),np.sin(a)]; A=X.T*w; R=np.diag(np.r_[0,np.tile(np.arange(1,K+1)**2.,2)])*w.sum()*2e-5; return np.linalg.solve(A@X+R,A@m)
def feval(b,p,K):
    a=2*np.pi*np.outer(p,np.arange(1,K+1)); return b[0]+np.cos(a)@b[1:K+1]+np.sin(a)@b[K+1:]
def shifts(t,m,e,s,f,c,tm,K=8,rng=0.12,minpt=20,groups=None):
    """phase shift of every season against the common template; returns rows t,shift(cycles),err,n,amp factor,rms ; phase = f x + c x^2/2"""
    x=t-tm; p=f*x+0.5*c*x*x; w=1/e**2; b=fourier(p%1,m,w,K); r=m-feval(b,p%1,K); sc=1.4826*np.median(np.abs(r/e)); g=np.abs(r)<5*max(sc,1)*e+0.15*np.abs(m); b=fourier(p[g]%1,m[g],w[g],K)
    gr=np.arange(-rng,rng+1e-9,0.002); gg=np.arange(4096)/4096.; T=feval(b,gg,K); R=[]; s=s if groups is None else groups
    for k in np.unique(s):
        q=(s==k)&g
        if q.sum()<minpt: continue
        pk,mk,wk=p[q],m[q],w[q]; ch=np.empty(len(gr)); am=np.empty(len(gr))
        def one(d):
            y=T[(((pk-d)%1)*4096).astype(int)%4096]; S=wk.sum(); my=(wk*y).sum()/S; mm=(wk*mk).sum()/S; yy=(wk*(y-my)**2).sum(); a=(wk*(y-my)*(mk-mm)).sum()/max(yy,1e-12); return (wk*(mk-mm-a*(y-my))**2).sum(),a
        for j,d in enumerate(gr): ch[j],am[j]=one(d)
        ch=np.where(am>0,ch,ch.max()+1); i=int(ch.argmin()); red=max(ch[i]/(q.sum()-3),1.0); lo=max(i-6,0); hi=min(i+7,len(gr)); z=np.polyfit(gr[lo:hi]-gr[i],ch[lo:hi]/red,2)
        if z[0]<=0: continue
        d=gr[i]-z[1]/(2*z[0]); er=1/np.sqrt(z[0]); 
        if abs(d-gr[i])>0.02: d=gr[i]
        R.append((np.average(t[q],weights=wk),d,er,q.sum(),am[i],np.sqrt(ch[i]/wk.sum()),k))
    return np.array(R).reshape(-1,7),b
def wls(X,y,e):
    A=X/e[:,None]; C=np.linalg.inv(A.T@A); b=C@(A.T@(y/e)); return b,C,float((((y-X@b)/e)**2).sum())
def oneset(a,f0,rel=4e-3,nb=30):
    t,m,e,s=prep(a)
    if len(t)<60: return None
    w=1/(e**2+0.01**2); f,q,q2,x=pdm(t,m,w,f0,rel,nb); tm=t.mean(); R,b=shifts(t,m,e,s,f,0,tm,K=6)
    if len(R)<3: return None
    ee=np.hypot(R[:,2],0.002); X=np.c_[np.ones(len(R)),R[:,0]-tm]; g=np.ones(len(R),bool)
    for _ in range(2):
        if g.sum()<3: break
        B,C,ch=wls(X[g],R[g,1],ee[g]); rs=np.abs(R[:,1]-X@B)/ee; g=rs<max(5*np.sqrt(max(ch/max(g.sum()-2,1),1)),5)
    sc=np.sqrt(max(ch/max(g.sum()-2,1),1)); f2=f-B[1]; tw=np.average(R[g,0],weights=1/ee[g]**2)
    return dict(f=f2,ef=sc*np.sqrt(C[1,1]),t=tw,ev=q,ev2=q2,ns=int(g.sum()),chi=ch/max(g.sum()-2,1),b=b,n=len(t),amp=float(np.ptp(feval(b,np.arange(200)/200.,6))))
def full(a,f3,t3,f4,t4,K=8,it=4,sets=None,minpt=20):
    """one phase count 2001-2024: phase = f x + c x^2/2 with f,c from the two surveys, then refined by the season shifts with a cubic"""
    t,m,e,s=prep(a); c=(f4-f3)/(t4-t3); tm=0.5*(t3+t4); f=0.5*(f3+f4); d3=0.0; hist=[]
    for k in range(it):
        x=t-tm; tt=t+0.0; 
        # absorb the cubic term by warping: phase = f x + c x^2/2 + d x^3/6 ; pass as effective time
        ph=f*x+0.5*c*x*x+d3*x**3/6; te=tm+ph/f; R,b=shifts(te,m,e,s,f,0,tm,K=K,rng=0.25 if k==0 else 0.12,minpt=minpt)
        if len(R)<5: return None
        ts=np.array([np.average(t[s==g]) for g in R[:,6]]); X=np.vander((ts-tm)/YR,4,increasing=True); ee=np.hypot(R[:,2],0.0015); g=np.ones(len(R),bool)
        for _ in range(3):
            if g.sum()<6: break
            B,C,ch=wls(X[g],R[g,1],ee[g]); rs=np.abs(R[:,1]-X@B)/ee; g=rs<6*np.sqrt(max(ch/max(g.sum()-4,1),1))
        if k<it-1: f=f-B[1]/YR; c=c-2*B[2]/YR**2; d3=d3-6*B[3]/YR**3
    x=(ts-tm); O=f*x+0.5*c*x*x+d3*x**3/6   # model cycles; total cycles = O - shift sign: minimum at template phase => count N(t)=O-shift
    return dict(f=f,c=c,d3=d3,tm=tm,ts=ts,N=O-R[:,1],e=ee,sh=R[:,1],n=R[:,3],am=R[:,4],rms=R[:,5],chi=ch/max(g.sum()-4,1),scat=float(np.std(R[g,1]-X[g]@B)),good=g,b=b,set=np.array([1 if q<1200 else 3 if q<5200 else 4 for q in ts]))
def binshape(b,K,amp_err):
    """depths of the two minima half a cycle apart, in template units"""
    g=np.arange(400)/400.; y=feval(b,g,K); i=int(y.argmax()); j=(i+200)%400; w=[(j+k)%400 for k in range(-24,25)]; y2=y[w].max(); return y[i]-np.percentile(y,20),y2-np.percentile(y,20)
