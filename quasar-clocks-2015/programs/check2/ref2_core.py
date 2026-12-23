"""The check program's own statistic. For each quasar the OLD curve (2002-2013) gives a full forecast (frequency, phase, size, all with errors);
the NEW curve (Gaia DR4 + ZTF) is then scored: lnB = ln p(new|old, steady sine + flicker) - ln p(new|old, flicker only), and slope alpha = new light change per forecast light change (1 = clock, 0 = none)."""
import os
for v in ('OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[v]='1'
import numpy as np, json, csv
from scipy.linalg import solve_triangular
from scipy.optimize import minimize
from scipy.special import logsumexp
T0=55000.; TG=json.load(open('data/targets.json')); OP=json.load(open('data/oldpts.json')); EPH={int(r['n']):r for r in csv.DictReader(open('check2/out/ref_ephem.csv'))}
ZZ={int(l.split('\t')[0]):float(l.split('\t')[4]) for l in open('data/graham15.tsv') if l[:8].strip().isdigit()}
SG=np.array([.03,.045,.065,.095,.14,.2,.29]); TA=np.array([50.,120.,280.,650.,1500.,3500.]); SA=.15
def bins(t,m,e,w=15.):
    o=np.argsort(t); t,m,e=t[o],m[o],e[o]; r=np.array([m[i]-np.median(m[abs(t-t[i])<60]) for i in range(len(t))]); s=1.4826*np.median(abs(r))+.01; g=abs(r)<5*np.hypot(s,e); t,m,e=t[g],m[g],e[g]
    b=np.floor(t/w); out=[]
    for u in np.unique(b): q=b==u; W=1/(e[q]**2+1e-4); out.append((np.average(t[q],weights=W),np.average(m[q],weights=W),W.sum()**-.5))
    return np.array(out)
def new(tid,use='GZ'):
    v=TG[tid]; S=[]
    f='data/lc/%s.json'%v['gid']
    if 'G' in use and os.path.exists(f):
        t,x,e=(np.array(q,float) for q in json.load(open(f))['G']); g=(x>0)&(e<.1*abs(x)); t,x,e=t[g]+55197.,x[g],e[g]
        if len(t)>5: S.append((bins(t,-2.5*np.log10(x),1.0857*e/x),0))
    if 'Z' in use:
        for o in v['oid']:
            f='data/ztf/%s.csv'%o
            if o and os.path.exists(f):
                a=np.array([l.split(',')[:3] for l in open(f).read().split('\n')[1:] if l.count(',')>=3],float).reshape(-1,3)
                if len(a)>5: S.append((bins(*a.T),1))
    if not S: return None
    t=np.concatenate([b[:,0] for b,_ in S]); y=np.concatenate([b[:,1] for b,_ in S]); e=np.concatenate([b[:,2] for b,_ in S]); k=np.concatenate([np.full(len(b),i) for b,i in S]); g=t>56860; return t[g],y[g],e[g],k[g]
def old(n):
    out=[]
    for i,s in enumerate('CL'):
        a=np.array([(p[0],p[1]) for p in OP[str(n)] if p[3]==s],float)
        if len(a)>4: b=bins(a[:,0],a[:,1],np.full(len(a),.05)); out+= [(x[0],x[1],.02,i) for x in b]
    a=np.array(out); return a[:,0],a[:,1],a[:,2],a[:,3].astype(int)
def H0(k): u=np.unique(k); return (k[:,None]==u[None]).astype(float)
def white(t,y,e,k,z):
    d=abs(t[:,None]-t[None]); H=H0(k); ks=np.unique(k)
    def f(p):
        s,ta=np.exp(p[:2]); w=np.exp(p[2:]); W=np.zeros(len(t))
        for i,u in enumerate(ks): W[k==u]=w[i]
        try: L=np.linalg.cholesky(s*s*np.exp(-d/ta)+np.diag(e*e+W*W))
        except Exception: return 1e9
        U=solve_triangular(L,np.c_[H,y],lower=True); q,r=np.linalg.qr(U[:,:-1]); v=U[:,-1]-q@(q.T@U[:,-1]); return .5*v@v+np.log(np.diag(L)).sum()+np.log(abs(np.diag(r))).sum()+.5*((p[0]+2.3)/.7)**2+.5*((p[1]-np.log(300*(1+z)))/1.)**2+.5*(((p[2:]+3.7)/.7)**2).sum()
    r=minimize(f,[-2.3,np.log(300*(1+z))]+[-3.7]*len(ks),method='Nelder-Mead',options=dict(maxfev=160,xatol=.05,fatol=.05)); p=np.exp(r.x); return p[0],p[1],p[2:]
def suff(t,y,e,k,w,fs):
    """for every noise cell: yy+2 logdet, and for every frequency G (2x2), h (2); basis -cos,-sin of 2 pi f (t-T0)"""
    ks=np.unique(k); W=np.zeros(len(t))
    for i,u in enumerate(ks): W[k==u]=w[i]
    d=abs(t[:,None]-t[None]); H=H0(k); a=2*np.pi*(t-T0)[:,None]*fs[None]; X=np.c_[-np.cos(a),-np.sin(a)]; J=len(fs); c0=[];G=[];h=[];Uy=[];UX=[]
    for s in SG:
        for ta in TA:
            L=np.linalg.cholesky(s*s*np.exp(-d/ta)+np.diag(e*e+W*W)); U=solve_triangular(L,np.c_[H,X,y],lower=True,check_finite=False); m=H.shape[1]; q,r=np.linalg.qr(U[:,:m]); V=U[:,m:]; V=V-q@(q.T@V); c,sn,v=V[:,:J],V[:,J:2*J],V[:,-1]
            c0.append(-.5*v@v-np.log(np.diag(L)).sum()-np.log(abs(np.diag(r))).sum()); G.append(np.array([(c*c).sum(0),(c*sn).sum(0),(sn*sn).sum(0)])); h.append(np.array([c.T@v,sn.T@v]))
    return np.array(c0),np.array(G),np.array(h)          # (C), (C,3,J), (C,2,J)
def rot(G,h,fs,dl):
    """old times shifted by dl days: basis(t+dl)"""
    c,s=np.cos(2*np.pi*fs*dl),np.sin(2*np.pi*fs*dl); a,b,d=G[:,0],G[:,1],G[:,2]; x,y=h[:,0],h[:,1]     # cos' = c cos - s sin ; sin' = s cos + c sin
    return np.stack([c*c*a-2*c*s*b+s*s*d, c*s*a+(c*c-s*s)*b-c*s*d, s*s*a+2*c*s*b+c*c*d],1), np.stack([c*x-s*y, s*x+c*y],1)
def ev(G,h):
    l=1/SA**2; a,b,d=G[:,0]+l,G[:,1],G[:,2]+l; D=a*d-b*b; return .5*(d*h[:,0]**2-2*b*h[:,0]*h[:,1]+a*h[:,1]**2)/D-.5*np.log(D)+np.log(l)
def prior(z): s=-.5*((np.log(SG)-np.log(.1))/.7)**2; t=-.5*((np.log(TA)-np.log(300*(1+z)))/1.)**2; p=(s[:,None]+t[None]).ravel(); return p-logsumexp(p)
def freqs(P,T): f=1/P+np.linspace(-.5,.5,41)/T; return f[f>.25/T]
def score(O,N,fs,z,shifts=(0.,)):
    pr=prior(z); co,Go,ho=O; cn,Gn,hn=N; C=len(pr); J=len(fs); out=[]
    l0o=logsumexp(pr+co); l0=logsumexp(pr+co+cn)-l0o; cb=int(np.argmax(pr+cn))
    for dl in shifts:
        G,h=(Go,ho) if dl==0 else rot(Go,ho,fs,dl); e1=pr[:,None]+co[:,None]+ev(G,h); l1o=logsumexp(e1); l1=logsumexp(pr[:,None]+co[:,None]+cn[:,None]+ev(G+Gn,h+hn))-l1o
        W=np.exp(e1-l1o); lam=1/SA**2; a,b,d=G[:,0]+lam,G[:,1],G[:,2]+lam; D=a*d-b*b; mu=np.stack([(d*h[:,0]-b*h[:,1])/D,(a*h[:,1]-b*h[:,0])/D],1)   # C,2,J
        m=(W[:,None]*mu).sum(0); wj=W.sum(0)                                            # forecast mean coefficients per frequency (already weighted)
        # slope: forecast p = sum_j X_j m_j ; needs cross terms between frequencies -> approximated on the median frequency after rotation about the new data's mid time
        out.append((l1-l0,m,wj))
    return out,cb
def slope(N_raw,w,fs,m,cell):
    """regress new data on the forecast mean curve and on its quarter-cycle partner"""
    t,y,e,k=N_raw; ks=np.unique(k); W=np.zeros(len(t))
    for i,u in enumerate(ks): W[k==u]=w[i]
    s,ta=SG[cell//len(TA)],TA[cell%len(TA)]; a=2*np.pi*(t-T0)[:,None]*fs[None]; p=-np.cos(a)@m[0]-np.sin(a)@m[1]; q=-np.sin(a)@m[0]+np.cos(a)@m[1]
    L=np.linalg.cholesky(s*s*np.exp(-abs(t[:,None]-t[None])/ta)+np.diag(e*e+W*W)); U=solve_triangular(L,np.c_[H0(k),p,q,y],lower=True); mm=len(ks); Q,_=np.linalg.qr(U[:,:mm]); V=U[:,mm:]; V=V-Q@(Q.T@V); p,q,v=V.T
    return p@v,p@p,q@v,q@q
def combine(num,den,s0=.4):
    a=num/den; W=1/(1/den+s0**2); return (W*a).sum()/W.sum()
FG=np.linspace(0,1,401)
def mix(B): l=np.logaddexp(np.log(np.maximum(1-FG,1e-300))[:,None],np.log(np.maximum(FG,1e-300))[:,None]+B[None]).sum(1); w=np.exp(l-l.max()); w/=w.sum(); return FG[np.argmax(l)],FG[min(400,np.searchsorted(np.cumsum(w),.95))]
