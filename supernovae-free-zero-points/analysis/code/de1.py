"""Program 1 of lane darkenergy. Background distances, DESI BAO, compressed CMB, supernova lists with free zero points per telescope."""
import numpy as np,json,os
from scipy.optimize import minimize
from scipy.stats import chi2,norm
B=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/data/'; c=299792.458
R=json.load(open(B+'camb_ref.json')); r=np.array(R['rows'])
# quadratic fits in logs to CAMB for z*, r*, rd
X=lambda ob,obc:np.stack([np.ones_like(ob),np.log(ob/.0222),np.log(obc/.141),np.log(ob/.0222)**2,np.log(obc/.141)**2,np.log(ob/.0222)*np.log(obc/.141)],-1)
FZ,FR,FD=[np.linalg.lstsq(X(r[:,0],r[:,1]),np.log(r[:,k]),rcond=None)[0] for k in (2,3,5)]
og=2.4728e-5; NM=2.0308; NV=3.044-NM; Y0=0.06/(8.617333e-5*2.7255*(4/11)**(1/3)*(3.044/3)**.25); onu=.22711*og*NV*.3173*Y0
def E2h2(z,obc,h2,w0,wa):  # H^2/(100)^2
    a=1/(1+z); y=Y0/(1+z)  # shape of Komatsu et al. 2011 for ONE massive kind
    rad=og*(1+.22711*NM)*a**-4+.22711*og*NV*a**-4*(1+(.3173*y)**1.83)**(1/1.83)
    r0=og*(1+.22711*NM)+.22711*og*NV*(1+(.3173*Y0)**1.83)**(1/1.83)
    ode=h2-obc-r0
    return obc*a**-3+rad+ode*a**(-3*(1+w0+wa))*np.exp(-3*wa*(1-a))
gx,gw=np.polynomial.legendre.leggauss(6)
ZN=np.expm1(np.concatenate([np.linspace(0,np.log(3.4),61)])); UN=np.log1p(ZN)   # nodes for distances, z 0..2.4
_u=(UN[:-1,None]+np.diff(UN)[:,None]*(gx+1)/2).ravel(); _w=(np.diff(UN)[:,None]*gw/2).ravel()
hx,hw=np.polynomial.legendre.leggauss(40)
def dist(P):
    """P: (n,5) = ob,obc,H0,w0,wa. returns DM at nodes (n,61), rd, 100theta*"""
    P=np.atleast_2d(P); ob,obc,H0,w0,wa=[P[:,i:i+1] for i in range(5)]; h2=(H0/100)**2
    z=np.expm1(_u)[None]; f=np.exp(_u)[None]/np.sqrt(np.maximum(E2h2(z,obc,h2,w0,wa),1e-9))*c/100*_w
    DM=np.concatenate([np.zeros((len(P),1)),np.cumsum(f.reshape(len(P),-1,6).sum(2),1)],1)
    XX=X(ob[:,0],obc[:,0]); zs=np.exp(XX@FZ); rs=np.exp(XX@FR); rd=np.exp(XX@FD)
    u1=np.log1p(zs)[:,None]; u=UN[-1]+(u1-UN[-1])*(hx+1)/2; g=np.exp(u)/np.sqrt(np.maximum(E2h2(np.expm1(u),obc,h2,w0,wa),1e-9))*c/100
    DS=DM[:,-1]+(g*hw).sum(1)*(u1[:,0]-UN[-1])/2
    return DM,rd,100*rs/DS
from scipy.interpolate import CubicSpline
_S=CubicSpline(UN,np.eye(61),axis=0)
def Wn(z): return _S(np.log1p(z))          # nodes -> value (cubic spline, linear in node values)
class BAO:
    def __init__(s,f='bao/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb'):
        L=[l.split() for l in open(B+'gh/'+f+'_mean.txt') if l[0]!='#']; s.z=np.array([float(l[0]) for l in L]); s.d=np.array([float(l[1]) for l in L]); s.k=[l[2] for l in L]
        s.C=np.loadtxt(B+'gh/'+f+'_cov.txt'); s.I=np.linalg.inv(s.C); s.W=Wn(s.z)
        s.iV=np.array([k[:2]=='DV' for k in s.k]); s.iM=np.array([k[:2]=='DM' for k in s.k]); s.iH=np.array([k[:2]=='DH' for k in s.k])
    def model(s,P,DM,rd):
        P=np.atleast_2d(P); dm=DM@s.W.T; H=100*np.sqrt(np.maximum(E2h2(s.z[None],P[:,1:2],(P[:,2:3]/100)**2,P[:,3:4],P[:,4:5]),1e-9)); dh=c/H
        return np.where(s.iV,(s.z*dm**2*dh)**(1/3),np.where(s.iM,dm,dh))/rd[:,None]
    def chi2(s,m): q=m-s.d; return np.einsum('ij,jk,ik->i',q,s.I,q)
CMB={'desi':(np.array([1.041,.02223,.14208]),1e-9*np.array([[66.21,1.2444,-11.929],[1.2444,21.344,-94.001],[-11.929,-94.001,1488.4]])),   # A1, A2 of 2503.14738, in 100 theta*
     'spa':(np.array([1.041003,.02243963,.14097667]),1e-9*np.array([[44.434,4.1749,-79.866],[4.1749,9.8960,-42.219],[-79.866,-42.219,1221.7]]))}   # 2611.33334
def cmbchi2(P,th,which):
    m,C=CMB[which]; q=np.stack([th,P[:,0],P[:,1]],1)-m; return np.einsum('ij,jk,ik->i',q,np.linalg.inv(C),q)
def load(name):
    """returns z, zhel, mu, cov, group"""
    if name in('pp','ppfix'):
        f=B+'gh/sn/PantheonPlus/'; L=[l.split() for l in open(f+'Pantheon+SH0ES.dat')]; h=L[0]; L=L[1:]; g=lambda k,LL=L,hh=h:np.array([float(x[hh.index(k)]) for x in LL])
        z=g('zHD'); zh=g('zHEL'); m=g('m_b_corr'); s=g('IDSURVEY').astype(int); n=len(z)
        if name=='ppfix':
            K=[l.split() for l in open(B+'gh/panfix/Pantheon+SH0ES_HoytFixLowZbiasCorr.dat') if l[0]!='#']; hk=K[0]; K=K[1:]; assert len(K)==n and all(b[0].startswith(a[0]) and a[1]==b[1] for a,b in zip(K,L)); m=np.array([float(x[hk.index('m_b_corr')]) for x in K])
        C=np.fromfile(f+'Pantheon+SH0ES_STAT+SYS.cov',sep=' ')[1:].reshape(n,n); k=z>.01; return z[k],zh[k],m[k],C[np.ix_(k,k)],s[k],[L[i][0] for i in np.where(k)[0]]
    if name=='des5':
        L=[l.strip().split(',') for l in open(B+'gh/sn/DESY5/DES-SN5YR_HD.csv')][1:]; n=len(L); C=np.loadtxt(B+'gh/sn/DESY5/covsys_000.txt',skiprows=1).reshape(n,n); a=np.array([[float(y) for y in x[1:]] for x in L])
        return a[:,2],a[:,3],a[:,4],C+np.diag(a[:,5]**2),a[:,0].astype(int),[x[0] for x in L]
    if name=='dov':
        L=[l.strip().split(',') for l in open(B+'gh/sn/DES-Dovekie/DES-Dovekie_HD.csv')][1:]; a=np.array([[float(y) for y in x] for x in L]); d=np.load(B+'gh/sn/DES-Dovekie/covtot_inv_000.npz'); n=int(d[d.files[0]][0]); I=np.zeros((n,n)); I[np.triu_indices(n)]=d[d.files[1]]; I=I+np.triu(I,1).T; assert n==len(a)
        C=np.linalg.inv(I); return a[:,2],a[:,3],a[:,4],(C+C.T)/2,a[:,1].astype(int),None
    if name=='un3':
        L=[l.split() for l in open(B+'gh/sn/Union3/lcparam_full.txt') if l[0]!='#']; z=np.array([float(x[1]) for x in L]); m=np.array([float(x[4]) for x in L]); C=np.fromfile(B+'gh/sn/Union3/mag_covmat.txt',sep=' ')[1:].reshape(len(z),-1); return z,z,m,C,np.zeros(len(z),int),None
    if name=='un31':
        from astropy.table import Table
        import re
        L=[l for l in open(B+'gh/union31/mu_binned.ecsv') if l[0]!='#'][1:]; z=[];m=[];C=[]
        for l in L:
            a=l.split(' ',3); z.append(float(a[0])); m.append(float(a[1])); C.append([float(x) for x in re.findall(r'[-+0-9.eE]+',a[3])])
        z=np.array(z); from astropy.cosmology import FlatLambdaCDM
        return z,z,np.array(m)+FlatLambdaCDM(H0=70,Om0=.3).distmod(z).value,np.array(C),np.zeros(len(z),int),None
class SN:
    """chi2 of a list, with one free zero point for each group; everything compressed on the distance nodes"""
    def __init__(s,z,zh,mu,C,grp):
        import scipy.linalg as sl
        s.n=len(z); g=np.unique(grp); s.ng=len(g); G=(grp[:,None]==g[None]).astype(float); y=mu-5*np.log10((1+zh))-25; s.W=Wn(z)
        # model = 5 log10 DM; spline of 5log10(DM) is singular at 0: spline the smooth ratio DM/(DM_ref) instead
        s.ref=dist(np.array([[.0224,.141,67.5,-1,0]]))[0][0]; s.lr=5*np.log10(CubicSpline(UN,s.ref)(np.log1p(z)))
        L=sl.cholesky(C,lower=True); A=np.concatenate([s.W,G,(y-s.lr)[:,None]],1); A=sl.solve_triangular(L,A,lower=True); s.logdet=2*np.log(np.diag(L)).sum()
        q,_=np.linalg.qr(A[:,61:61+s.ng]); N=A[:,:61]; N=N-q@(q.T@N); v=A[:,-1]; v=v-q@(q.T@v); s.F=N.T@N; s.b=N.T@v; s.c=v@v
    def x(s,DM):  # smooth node vector 5 log10(DM/DMref), value at z=0 by limit
        q=np.empty_like(DM); q[:,1:]=5*np.log10(DM[:,1:]/s.ref[1:]); q[:,0]=2*q[:,1]-q[:,2]; return q
    def chi2(s,DM,b=None,cc=None):
        x=s.x(DM); return np.einsum('ij,ij->i',x@s.F,x)-2*x@(s.b if b is None else b)+(s.c if cc is None else cc)
def add(*S):  # independent lists
    o=object.__new__(SN); o.F=sum(t.F for t in S); o.b=sum(t.b for t in S); o.c=sum(t.c for t in S); o.ref=S[0].ref; o.n=sum(t.n for t in S); o.ng=sum(t.ng for t in S); return o
def total(P,bao,cmb,sn):
    P=np.atleast_2d(P); DM,rd,th=dist(P); t=np.zeros(len(P))
    if bao is not None: t+=bao.chi2(bao.model(P,DM,rd))
    if cmb: t+=cmbchi2(P,th,cmb)
    if sn is not None: t+=sn.chi2(DM)
    return t
def fit(bao,cmb,sn,de):
    """minimum chi2; without CMB ob is fixed and H0 plays the part of rd h"""
    lo=np.array([-3,-3.]);
    def unpack(v):
        P=np.array([.0224,.141,67.5,-1,0.])
        P[1]=.141*np.exp(v[0]*.02); P[2]=67.5*np.exp(v[1]*.02); k=2
        if cmb: P[0]=.0224*np.exp(v[2]*.01); k=3
        if de: P[3]=-1+.1*v[k]; P[4]=.3*v[k+1]
        return P
    def f(v):
        P=unpack(v)
        if not(-3<=P[3]<=1 and -3<=P[4]<=2 and P[3]+P[4]<0 and .03<P[1]<.5 and 40<P[2]<120): return 1e6+1e3*np.abs(v).sum()
        return total(P,bao,cmb,sn)[0]
    best=None
    for st in ([(0,0)] if not de else [(1.5,-2),(5,-5),(0,0)]):
        v0=np.zeros((3 if cmb else 2)+(2 if de else 0)); 
        if de: v0[-2:]=st
        for it in range(4):
            q=minimize(f,v0,method='Nelder-Mead',options=dict(maxiter=4000,maxfev=4000,xatol=1e-5,fatol=1e-6,adaptive=True)); 
            if np.abs(q.x-v0).max()<1e-3: break
            v0=q.x
        if best is None or q.fun<best[0]: best=(q.fun,unpack(q.x))
    return best
sig=lambda d:norm.isf(chi2.sf(max(d,0),2)/2)

# ---- predictive score: how well do BAO+CMB foresee the supernovae under each model
def solveH(ob,obc,th,w0,wa):
    H=67.5*np.ones_like(ob); 
    for it in range(6):
        P=np.stack([ob,obc,H,w0,wa],1); t0=dist(P)[2]; P2=P.copy(); P2[:,2]*=1.001; g=(dist(P2)[2]-t0)/(.001*H); st=np.clip((th-t0)/g,-8,8); H=np.clip(H+st,35,130)
        if np.nanmax(np.abs(st))<1e-4: break
    return H
def lnpri(w): return np.where((w[:,0]>=-3)&(w[:,0]<=1)&(w[:,1]>=-3)&(w[:,1]<=2)&(w.sum(1)<0),0,-np.inf)
def posterior(bao,cmb,de,n=60000,seed=1,ch=10000):
    """weighted sample of P(theta|BAO,CMB). CMB prior drawn exactly, H0 solved from theta*, w0 wa by importance sampling"""
    g=np.random.default_rng(seed); m,C=CMB[cmb]
    def run(w,lq):
        k=len(w); q=g.multivariate_normal(m,C,k); out=[];lw=[];xs=[]
        for i in range(0,k,ch):
            s=slice(i,i+ch); H=solveH(q[s,1],q[s,2],q[s,0],w[s,0],w[s,1]); P=np.stack([q[s,1],q[s,2],H,w[s,0],w[s,1]],1); DM,rd,th=dist(P)
            l=-.5*bao.chi2(bao.model(P,DM,rd)); l=np.where(np.abs(th-q[s,0])<1e-4,l,-np.inf); out.append(P); lw.append(l); xs.append(DM)
        lw=np.concatenate(lw)+lnpri(w)-lq; lw=np.where(np.isfinite(lw),lw,-np.inf); return np.concatenate(out),np.concatenate(xs),lw-lw.max()
    if not de: return run(np.tile([-1.,0.],(n,1)),np.zeros(n))
    w=np.stack([g.uniform(-1.6,1,30000),g.uniform(-3,2,30000)],1); P,_,lw=run(w,np.zeros(len(w))); W=np.exp(lw); W/=W.sum(); mu=W@w; Cv=np.cov(w.T,aweights=W)*1.6; L=np.linalg.cholesky(Cv)
    e=g.standard_normal((n,2))/np.sqrt(g.chisquare(5,n)/5)[:,None]; w=mu+e@L.T; lq=-3.5*np.log1p((e**2).sum(1)/5); return run(w,lq)
def lme(a,axis=0): m=a.max(axis,keepdims=True); return (m+np.log(np.exp(a-m).sum(axis,keepdims=True))).squeeze(axis)
class Pred:
    def __init__(s,bao,cmb,n=60000,seed=1,keep=20000):
        s.s=[]; s.ess=[]
        for de in (0,1):
            P,DM,lw=posterior(bao,cmb,de,n,seed+de); W=np.exp(lw); W/=W.sum(); s.ess.append(1/(W**2).sum()); g=np.random.default_rng(seed+10+de); i=g.choice(len(W),keep,p=W); s.s.append((P[i],DM[i]))   # equal weights
    def score(s,sn,b=None):
        """ln p(SN|BAO,CMB;w0wa) - ln p(SN|BAO,CMB;LCDM). b: (61,k) mock data vectors or the real one"""
        B=(sn.b[:,None] if b is None else b); o=[]
        for P,DM in s.s:
            x=sn.x(DM); a=np.einsum('ij,ij->i',x@sn.F,x); tot=[]
            for i in range(0,B.shape[1],200): tot.append(lme(-.5*(a[:,None]-2*x@B[:,i:i+200]))-np.log(len(x)))
            o.append(np.concatenate(tot))
        return o[1]-o[0]
    def mocks(s,sn,k,seed=5):
        g=np.random.default_rng(seed); e,v=np.linalg.eigh(sn.F); L=v*np.sqrt(np.clip(e,0,None)); r=[]
        for P,DM in s.s:
            x=sn.x(DM[g.integers(0,len(DM),k)]); r.append(s.score(sn,(x@sn.F).T+L@g.standard_normal((61,k))))
        return r   # truth LCDM, truth w0wa
def telescopes(real=True,pplist='pp'):
    z,zh,m,C,g,_=load('dov'); k=g==10; D=SN(z[k],zh[k],m[k],C[np.ix_(k,k)],g[k]); z,zh,m,C,g,_=load(pplist); k=g!=10; Q=SN(z[k],zh[k],m[k],C[np.ix_(k,k)],g[k])
    if not real:
        for t in (D,Q): t.b=t.b*np.nan; t.c=np.nan
    return D,Q
