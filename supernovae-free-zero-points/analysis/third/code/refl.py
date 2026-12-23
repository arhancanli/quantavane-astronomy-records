"""Third program: own likelihood (nothing imported from the first two programs). Spectral (Chebyshev) distances; exact neutrino integral; conditional Gauss-Hermite rule over
(theta*, omega_b, omega_bc) at each node of a (w0, wa) trapezoid grid. Output of a posterior: weighted nodes with exact shapes, so any supernova list or mock can be scored."""
import numpy as np,json,os,scipy.linalg as sl
from scipy.stats import chi2 as X2,norm
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); G=os.path.join(os.path.dirname(HERE),'data','gh','')
C0=299792.458; KB=8.617333262e-5; TG=2.7255; OG=2.47282e-5
# neutrinos: three at T_nu for N=3.044, one with 0.06 eV; energy relative to massless by Gauss-Laguerre
TN=TG*(4/11)**(1/3)*(3.044/3)**.25; ONU=OG*7/8*(TN/TG)**4
_x,_w=np.polynomial.laguerre.laggauss(60); _f=_w*np.exp(_x)/(np.exp(_x)+1)
def rnu(a): 
    a=np.asarray(a); y=.06/(KB*TN)*a[...,None]; return ONU*(2+(np.sqrt(_x**2+y**2)*_x**2*_f).sum(-1)/(_x**3*_f).sum())*a**-4.
RN0=float(rnu(np.array(1.))); 
_la=np.linspace(-7.3,0,1500); _lr=np.log(rnu(np.exp(_la)))
frnu=lambda a: np.exp(np.interp(np.log(a),_la,_lr))
def h2(a,na,obc,h,w0,wa): return obc*a**-3+OG*a**-4+na+(h*h-obc-OG-RN0)*np.exp(-3*(1+w0+wa)*np.log(a)-3*wa*(1-a))
# Chebyshev-Lobatto nodes on u=ln(1+z) in [0,UM]
K=32; UM=np.log(3.4); _t=-np.cos(np.pi*np.arange(K+1)/K); UN=(_t+1)/2*UM; AN=np.exp(-UN); NN=rnu(AN)
_V=np.polynomial.chebyshev.chebvander(_t,K); _Vi=np.linalg.inv(_V)
_IV=np.stack([np.polynomial.chebyshev.chebval(_t,np.polynomial.chebyshev.chebint(np.eye(K+1)[k],lbnd=-1)) for k in range(K+1)],1); SM=(UM/2)*(_IV@_Vi)   # integral from 0 to node
def interp(z): return np.polynomial.chebyshev.chebvander(2*np.log1p(np.atleast_1d(z))/UM-1,K)@_Vi
_hx,_hw=np.polynomial.legendre.leggauss(48)
J=json.load(open(HERE+'/data/ref_camb.json')); _r=np.array(J['rows'])
_B=lambda ob,obc:(lambda x,y:np.stack([np.ones_like(x),x,y,x*x,y*y,x*y],-1))(np.log(ob/.0224),np.log(obc/.1415))
KZ,KR,KD=[np.linalg.lstsq(_B(_r[:,0],_r[:,1]),np.log(_r[:,i]),rcond=None)[0] for i in(2,3,5)]
def dist(P):
    ob,obc,H0,w0,wa=[P[:,i,None] for i in range(5)]; h=H0/100
    E=h2(AN[None],NN[None],obc,h,w0,wa); f=C0/100*np.exp(UN)/np.sqrt(np.maximum(E,1e-6)); DM=f@SM.T
    B=_B(ob[:,0],obc[:,0]); zs=np.exp(B@KZ); rs=np.exp(B@KR); rd=np.exp(B@KD); u1=np.log1p(zs)[:,None]; u=UM+(u1-UM)*(_hx+1)/2; a=np.exp(-u)
    D=DM[:,-1]+(C0/100*np.exp(u)/np.sqrt(np.maximum(h2(a,frnu(a),obc,h,w0,wa),1e-6))*_hw).sum(1)*(u1[:,0]-UM)/2
    return DM,rd,100*rs/D,(E>0).all(1)
_f0=G+'bao/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb'; _L=[l.split() for l in open(_f0+'_mean.txt') if l[0]!='#']
BZ=np.array([float(l[0]) for l in _L]); BD=np.array([float(l[1]) for l in _L]); BK=[l[2][:2] for l in _L]; BI=np.linalg.cholesky(np.linalg.inv(np.loadtxt(_f0+"_cov.txt"))).T; BW=interp(BZ); BA=1/(1+BZ); BN=rnu(BA)
def bao(P,DM,rd):   # whitened residuals (n,13)
    ob,obc,H0,w0,wa=[P[:,i,None] for i in range(5)]; dm=DM@BW.T; dh=C0/100/np.sqrt(np.maximum(h2(BA[None],BN[None],obc,H0/100,w0,wa),1e-6)); m=np.empty_like(dm)
    for i,k in enumerate(BK): m[:,i]=dm[:,i] if k=='DM' else dh[:,i] if k=='DH' else (BZ[i]*dm[:,i]**2*dh[:,i])**(1/3)
    return (m/rd[:,None]-BD)@BI.T
CMB={'spa':(np.array([1.041003,.02243963,.14097667]),1e-9*np.array([[44.434,4.1749,-79.866],[4.1749,9.8960,-42.219],[-79.866,-42.219,1221.7]])),
     'desi':(np.array([1.041,.02223,.14208]),1e-9*np.array([[66.21,1.2444,-11.929],[1.2444,21.344,-94.001],[-11.929,-94.001,1488.4]]))}
def solveH(q,w0,wa):   # H0 from theta* by secant steps; also d theta/d H0
    P=np.stack([q[:,1],q[:,2],np.full(len(q),67.),w0,wa],1); g=None
    for i in range(7):
        t=dist(P)[2]; Q=P.copy(); Q[:,2]*=1.0005; g=(dist(Q)[2]-t)/(.0005*P[:,2]); s=np.clip((q[:,0]-t)/g,-10,10); P[:,2]=np.clip(P[:,2]+s,30,140)
        if np.abs(s).max()<1e-6: break
    return P,g
class Post:
    """posterior of BAO+CMB prior. nodes: P, DM, lw (ln weight, prior flat and normalised in theta*,ob,obc,w0,wa -> evidences are comparable)"""
    def __init__(s,cmb='spa',de=1,dw=.02,da=.08,box=(-3.,1.,-3.,2.),nq=3,usebao=True,w0lim=(-1.8,1.),flatH=False,prune=1e-9,prior=None):
        m,C=(CMB[cmb] if isinstance(cmb,str) else cmb); L=np.linalg.cholesky(C)
        if de:
            a=np.linspace(max(box[0],w0lim[0]),min(box[1],w0lim[1]),int(round((min(box[1],w0lim[1])-max(box[0],w0lim[0]))/dw))+1); b=np.linspace(box[2],box[3],int(round((box[3]-box[2])/da))+1)
            A,B=[x.ravel() for x in np.meshgrid(a,b,indexing='ij')]; ta=np.ones(len(a)); tb=np.ones(len(b)); tb[0]=tb[-1]=.5
            if a[0]==box[0]: ta[0]=.5
            if a[-1]==box[1]: ta[-1]=.5
            W=(ta[:,None]*tb[None]).ravel()*(a[1]-a[0])*(b[1]-b[0]); k=A+B<-1e-9; area=(box[1]-box[0])*(box[3]-box[2])-.5*max(0,min(box[1]+box[3],99))**2 if box[1]+box[3]>0 and box[1]+box[2]<0 and box[0]+box[3]<0 else (box[1]-box[0])*(box[3]-box[2])
            if prior is not None: W=W*prior(A,B); area=1.
            A,B,W=A[k],B[k],W[k]/area
        else: A,B,W=np.array([-1.]),np.array([0.]),np.array([1.])
        n=len(A); f=lambda N,A,B:(lambda P,g:(P,g)+dist(P))(*solveH(m+N@L.T,A,B))
        # linearise the BAO residuals in the whitened prior coordinates, conditional gaussian
        cen=np.zeros((n,3)); 
        for it in range(2):
            P,g,DM,rd,th,ok=f(cen,A,B); r0=bao(P,DM,rd); Jm=np.empty((n,13,3))
            for i in range(3):
                e=cen.copy(); e[:,i]+=.3; P1,_,D1,R1,_,_=f(e,A,B); Jm[:,:,i]=(bao(P1,D1,R1)-r0)/.3
            H=np.einsum('nki,nkj->nij',Jm,Jm)+np.eye(3); rhs=-np.einsum('nki,nk->ni',Jm,r0)+np.einsum('nki,nkj,nj->ni',Jm,Jm,cen); cen=np.clip(np.linalg.solve(H,rhs[...,None])[...,0],-6,6)
        c0=np.sum(r0**2,1)
        S=np.linalg.cholesky(np.linalg.inv(H)); x,w=np.polynomial.hermite_e.hermegauss(nq); w=w/w.sum(); I=np.stack(np.meshgrid(x,x,x,indexing='ij'),-1).reshape(-1,3); WI=np.einsum('i,j,k->ijk',w,w,w).ravel()
        keep=np.where(c0<c0.min()+60)[0]; out=[]
        for blk in np.array_split(keep,max(1,len(keep)//600)):
            N=cen[blk,None]+np.einsum('nij,qj->nqi',S[blk],I); q=len(I); Nf=N.reshape(-1,3); a=np.repeat(A[blk],q); b=np.repeat(B[blk],q); P,g,DM,rd,th,ok=f(Nf,a,b)
            lnp=-.5*np.sum(bao(P,DM,rd)**2,1)*(1 if usebao else 0)-.5*np.sum(Nf**2,1); lq=-.5*np.tile(np.sum(I**2,1),len(blk)); det=np.repeat(np.log(np.abs(np.einsum('nii->n',S[blk]) if 0 else np.linalg.det(S[blk]))),q)
            lw=lnp-lq+np.tile(np.log(WI),len(blk))+det+np.log(np.repeat(W[blk],q))-(np.log(np.abs(g)) if flatH else 0); bad=(np.abs(th-(m+Nf@L.T)[:,0])>1e-6)|~ok; lw[bad]=-np.inf; out.append((P,DM,lw))
        s.P,s.DM,s.lw=[np.concatenate([o[i] for o in out]) for i in range(3)]; k=s.lw>s.lw.max()+np.log(prune); s.P,s.DM,s.lw=s.P[k],s.DM[k],s.lw[k]; s.x=shape(s.DM); s.lnZ=lse(s.lw); s.w=np.exp(s.lw-s.lnZ)
    def mean(s,l=None):
        w=s.w if l is None else np.exp(s.lw+l-lse(s.lw+l)); m=w@s.P[:,3:]; return m,np.sqrt(w@(s.P[:,3:]-m)**2)
REF=dist(np.array([[.0224,.141,68.,-1.,0.]]))[0][0]
def shape(DM): x=np.empty_like(DM); x[:,1:]=5*np.log10(DM[:,1:]/REF[1:]); x[:,0]=(np.polynomial.chebyshev.chebvander(np.array([-1.]),K-1)@np.linalg.pinv(np.polynomial.chebyshev.chebvander(_t[1:],K-1)))@x[:,1:].T; return x
def lse(a,axis=0): m=np.max(a,axis=axis,keepdims=True); return np.squeeze(m,axis)+np.log(np.sum(np.exp(a-m),axis=axis))
class SN:
    """quadratic form of a list on the node vector x; zero points of the columns of Z free (flat prior)"""
    def __init__(s,z,zh,mu,C,Z):
        W=interp(z); y=mu-5*np.log10(1+zh)-25-5*np.log10(W@np.concatenate([[0],REF[1:]])); L=np.linalg.cholesky(C); A=sl.solve_triangular(L,np.concatenate([Z,W,y[:,None]],1),lower=True); q,_=np.linalg.qr(A[:,:Z.shape[1]]); A=A-q@(q.T@A); A=A-q@(q.T@A)
        s.F=A[:,Z.shape[1]:-1].T@A[:,Z.shape[1]:-1]; s.b=A[:,Z.shape[1]:-1].T@A[:,-1]; s.c=A[:,-1]@A[:,-1]; s.n=len(z); s.ng=Z.shape[1]
        s.W=W; s.L=L; s.Z=Z; s.y=y
    def quad(s,x): return np.einsum('ij,ij->i',x@s.F,x)
    def lnL(s,x): return -.5*(s.quad(x)-2*x@s.b+s.c)
class Sum:
    def __init__(s,*T): s.F=sum(t.F for t in T); s.b=sum(t.b for t in T); s.c=sum(t.c for t in T); s.n=sum(t.n for t in T); s.ng=sum(t.ng for t in T)
    quad=SN.quad; lnL=SN.lnL
def score(p1,p0,sn):
    """S and its parts: best ln-likelihood difference on the nodes etc."""
    a=lse(p1.lw+sn.lnL(p1.x))-p1.lnZ; b=lse(p0.lw+sn.lnL(p0.x))-p0.lnZ; return a-b
def mocks(p1,p0,sn,xs,seed):   # xs (k,33) true shapes; returns S for each
    g=np.random.default_rng(seed); e,v=np.linalg.eigh(sn.F); R=v*np.sqrt(np.clip(e,0,None)); B=(xs@sn.F).T+R@g.standard_normal((K+1,len(xs))); o=[]
    for p in(p1,p0):
        a=p.lw-p.lnZ-.5*sn.quad(p.x); k=p.w>1e-7 if len(p.w)>1000 else np.ones(len(p.w),bool); k=k|(a>a.max()-25) if 0 else k; xx=p.x[k]; aa=a[k]; o.append(np.concatenate([lse(aa[:,None]+xx@B[:,i:i+50]) for i in range(0,B.shape[1],50)]))
    return o[0]-o[1]
def rd_pp(fn='sn/PantheonPlus/Pantheon+SH0ES.dat'):
    L=[l.split() for l in open(G+fn) if l.strip() and l[0]!='#']; h=L[0]; return {k:np.array([r[h.index(k)] for r in L[1:]]) for k in h}
def load(name):
    if name in('pp','ppfix'):
        t=rd_pp(); m=t['m_b_corr'].astype(float)
        if name=='ppfix': u=rd_pp('panfix/Pantheon+SH0ES_HoytFixLowZbiasCorr.dat'); assert (u['CID']==t['CID']).mean()>.9 and (u['IDSURVEY']==t['IDSURVEY']).all(); m=u['m_b_corr'].astype(float)
        n=len(m); C=np.loadtxt(G+'sn/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov',skiprows=1).reshape(n,n); z=t['zHD'].astype(float); k=z>.01; C=(C+C.T)/2
        return dict(z=z[k],zh=t['zHEL'].astype(float)[k],mu=m[k],C=C[np.ix_(k,k)],g=t['IDSURVEY'].astype(int)[k],id=t['CID'][k],ra=t['RA'].astype(float)[k],dec=t['DEC'].astype(float)[k],mjd=t['PKMJD'].astype(float)[k],bc=t['biasCor_m_b'].astype(float)[k])
    if name=='dov':
        a=np.loadtxt(G+'sn/DES-Dovekie/DES-Dovekie_HD.csv',delimiter=',',skiprows=1) if open(G+'sn/DES-Dovekie/DES-Dovekie_HD.csv').readline()[0]!='#' else np.loadtxt([l for l in open(G+'sn/DES-Dovekie/DES-Dovekie_HD.csv') if l[0]!='#'][1:],delimiter=',')
        f=np.load(G+'sn/DES-Dovekie/covtot_inv_000.npz'); n=len(a); I=np.zeros((n,n)); iu=np.triu_indices(n); I[iu]=f[f.files[1]]; I=I+I.T-np.diag(np.diag(I)); C=sl.cho_solve(sl.cho_factor(I),np.eye(n)); C=(C+C.T)/2
        return dict(z=a[:,2],zh=a[:,3],mu=a[:,4],C=C,g=a[:,1].astype(int),err=a[:,5])
    if name=='des5':
        L=[l.strip().split(',') for l in open(G+'sn/DESY5/DES-SN5YR_HD.csv')]; h=L[0]; a=np.array([[float(x) for x in r[1:]] for r in L[1:]]); n=len(a); C=np.loadtxt(G+'sn/DESY5/covsys_000.txt',skiprows=1).reshape(n,n); return dict(z=a[:,2],zh=a[:,3],mu=a[:,4],C=C+np.diag(a[:,5]**2),g=a[:,0].astype(int),id=np.array([r[0] for r in L[1:]]))
    if name=='un3':
        L=[l.split() for l in open(G+'sn/Union3/lcparam_full.txt') if l[0]!='#']; z=np.array([float(x[1]) for x in L]); m=np.array([float(x[4]) for x in L]); C=np.loadtxt(G+'sn/Union3/mag_covmat.txt',skiprows=1).reshape(len(z),-1); return dict(z=z,zh=z,mu=m,C=C,g=np.zeros(len(z),int))
def onehot(lab): u=sorted(set(lab)); return np.array([[1. if l==v else 0. for v in u] for l in lab])
def mk(d,sel=None,lab=None,extra=None):
    k=np.ones(len(d['z']),bool) if sel is None else sel; lab=np.zeros(len(d['z']),int) if lab is None else np.asarray(lab); C=d['C'] if extra is None else d['C']+extra
    return SN(d['z'][k],d['zh'][k],d['mu'][k],C[np.ix_(k,k)],onehot(lab[k]))
sig=lambda d:norm.isf(X2.sf(max(d,0),2)/2)
def best(cmb,sn,de,usebao=True,starts=((.1,-.4),(.45,-1.3))):
    """exact minimum of chi2 (BAO+CMB prior+SN) by BFGS-free Newton on whitened residual vector (least squares)"""
    from scipy.optimize import least_squares
    m,C=(CMB[cmb] if isinstance(cmb,str) else cmb) if cmb else (np.array([1.041,.0224,.141]),np.diag([.02,1e-7,.03])**2); Li=np.linalg.inv(np.linalg.cholesky(C))
    if sn is not None: e,v=np.linalg.eigh(sn.F); k=e>1e-9*e.max(); R=(v[:,k]*np.sqrt(e[k])).T; t=(v[:,k]/np.sqrt(e[k])).T@sn.b; cc=sn.c-t@t
    else: cc=0
    def res(p):
        P=np.array([[p[0]*.0224,p[1]*.141,p[2]*68,(-1+p[3]) if de else -1.,p[4] if de else 0.]]); DM,rd,th,ok=dist(P); r=[]
        if usebao: r.append(bao(P,DM,rd)[0])
        r.append(Li@(np.array([th[0],P[0,0],P[0,1]])-m)*(1 if cmb else np.array([1e-3,1,1e-6])))
        if sn is not None: r.append(R@shape(DM)[0]-t)
        return np.concatenate(r)
    o=None
    for s0 in(starts if de else ((0,0),)):
        p0=np.array([1,1,1,*s0]) if de else np.array([1.,1,1]); lo=[.8,.5,.6,-2,-3] if de else [.8,.5,.6]; hi=[1.2,1.6,1.6,2,2] if de else [1.2,1.6,1.6]
        q=least_squares(res,p0,bounds=(lo,hi),x_scale=np.array([.01,.02,.02,.2,.6])[:len(p0)],xtol=1e-13,ftol=1e-13,gtol=1e-13)
        if o is None or 2*q.cost+cc<o[0]: o=(2*q.cost+cc,np.array([q.x[0]*.0224,q.x[1]*.141,q.x[2]*68,(-1+q.x[3]) if de else -1.,q.x[4] if de else 0.]))
    return o
