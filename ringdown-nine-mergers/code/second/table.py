import numpy as np,lal,lalsimulation as ls,sys,time
from scipy.optimize import least_squares,brentq
sys.path.insert(0,__file__.rsplit('/',1)[0]); D=__file__.rsplit('/code',1)[0]+'/data'
# own Kerr table: Leaver continued fraction in r, spectral in the angle
def ang(c,l=2,m=2,s=-2,n=12):
    L=np.arange(2,2+n); M=np.zeros((n,n),complex)
    F=lambda s,l,m: np.sqrt(((l+1)**2-m*m)*((l+1)**2-s*s)/((2*l+1)*(2*l+3)))/(l+1); G=lambda s,l,m: np.sqrt((l*l-m*m)*(l*l-s*s)/(4*l*l-1))/l if l>0 else 0; Hh=lambda s,l,m: -m*s/(l*(l+1))
    X=np.zeros((n+4,n+4))
    for i,ll in enumerate(np.arange(2,2+n+4)):
        X[i,i]=Hh(s,ll,m)
        if i+1<n+4: X[i+1,i]=F(s,ll,m); X[i,i+1]=G(s,ll+1,m)
    X2=X@X; M=np.diag((L*(L+1)-s*(s+1)).astype(complex))-(c*c*X2[:n,:n]-2*c*s*X[:n,:n]); e=np.linalg.eigvals(M); return e[np.argmin(abs(e-(4-0+ (6-4) if False else 4)))]   # A for l=2: 4 at c=0
def cf(w,a,s=-2,m=2,N=300):            # Leaver with 2M=1 units -> use M=1/2
    a=a/2; w=2*w; A=ang(a*w); b=np.sqrt(1-4*a*a); i=1j; k=(w/2-a*m)
    c0=1-s-i*w-2*i/b*k; c1=-4+2*i*w*(2+b)+4*i/b*k; c2=s+3-3*i*w-2*i/b*k; c3=w*w*(4+2*b-a*a)-2*a*m*w-s-1+(2+b)*i*w-A+(4*w+2*i)/b*k; c4=s+1-2*w*w-(2*s+3)*i*w-(4*w+2*i)/b*k
    n=np.arange(0,N+1); al=n*n+(c0+1)*n+c0; be=-2*n*n+(c1+2)*n+c3; ga=n*n+(c2-3)*n+c4-c2+2; r=-1+0j
    for j in range(N,0,-1): r=ga[j]/(be[j]-al[j]*r)
    return be[0]-al[0]*r
def qnm(a,g):
    w=g
    for _ in range(40):
        h=1e-6; f=cf(w,a); d=(cf(w+h,a)-cf(w-h,a))/(2*h); dw=f/d; w-=dw
        if abs(dw)<1e-11: break
    return w
aa=np.concatenate([np.linspace(0,.9,91),np.linspace(.905,.985,17)]); g=.37367-.08896j; W=[]
for a in aa: g=qnm(a,g if len(W)<2 else 2*W[-1]-W[-2] if a<.9 else g); W.append(g)
W=np.array(W); 
for a,ref in ((0,.373672-.088962j),(.7,.532600-.080793j)): print('qnm check',a,W[np.argmin(abs(aa-a))],ref)
np.savez(D+'/qnm.npz',a=aa,w=W.real,tau=-1/W.imag)
from core_basis import basis
x=np.concatenate([-np.geomspace(5200,20,700),np.arange(-19.8,12,.2),np.arange(12,140,.5)]); x[np.argmin(abs(x))]=0
deg=(5,7); qs=.5*(1.2)+.4*np.cos(np.pi*(np.arange(9)+.5)/9); qs=np.r_[qs,1.0]; cs=.93*np.cos(np.pi*(np.arange(12)+.5)/12)
def one(approx,q,c,M=100.,fl=6.3):
    hp,hc=ls.SimInspiralChooseTDWaveform(M*q/(1+q)*0+M/(1+q)*lal.MSUN_SI,M*q/(1+q)*lal.MSUN_SI,0,0,c,0,0,c,1e9*lal.PC_SI,0,0,0,0,0,1/8192.,fl*(1.15 if q<.4 else 1.),0.,None,approx)
    h=hp.data.data-1j*hc.data.data; A=abs(h); i=A.argmax(); al,be,ga=np.log(A[i-1:i+2]); dl=.5*(al-ga)/(al-2*be+ga); t=(np.arange(len(h))-i-dl)/8192./(M*lal.MTSUN_SI); ph=np.unwrap(np.angle(h)); ph=ph-np.interp(0,t,ph); 
    if ph[i+20]<ph[i]: ph=-ph
    ok=A>A.max()*3e-6; last=len(A)-1-np.argmax(ok[::-1]); lA=np.log(A/A[i]+1e-12); return t[:last],lA[:last],ph[:last]
def build(approx,fn):
    LA=[];PH=[];PAR=[];MF=[];XF=[];E=[];C=[]; t0=time.time(); worst=0
    for q in qs:
        eta=q/(1+q)**2
        for c in cs:
            t,lA,ph=one(approx,q,c)
            if t[0]>x[0]: worst=max(worst,t[0]-x[0])
            xf=ls.SimIMRPhenomXFinalSpin2017(eta,c,c); mf=1-ls.SimIMRPhenomXErad2017(eta,c,c); w=np.interp(xf,aa,W.real)/mf; tau=np.interp(xf,aa,-1/W.imag)*mf
            a=np.interp(x,t,lA); p=np.interp(x,t,ph); j=(x>55); a=np.where(j,np.interp(55,x,a)-(x-55)/tau,a); p=np.where(j,np.interp(55,x,p)+(x-55)*w,p)
            j=(x>=0)&(x<50); X=x[j]; wp=(np.interp(.5,t,ph)-np.interp(-.5,t,ph))
            fa=lambda v: -X/tau+np.log(np.maximum(1e-9,np.cosh(v[1])**2/(tau*np.exp(v[0]))*np.tanh(np.exp(v[0])*X+v[1])+1-np.cosh(v[1])*np.sinh(v[1])/(tau*np.exp(v[0]))))-a[j]
            fp=lambda v: w*X+(w-wp)*(1+np.exp(v[1]))/(np.exp(v[0])*np.exp(v[1]))*np.log((1+np.exp(v[1])*np.exp(-np.exp(v[0])*X))/(1+np.exp(v[1])))-p[j]
            ra=least_squares(fa,[np.log(.08),-.4]); rp=least_squares(fp,[np.log(.13),np.log(1.)],bounds=([-6,-6],[1,4]))
            LA.append(a);PH.append(p*eta);PAR.append([*ra.x,*rp.x,wp]);MF.append(mf);XF.append(xf);E.append(eta);C.append(c); worst=max(worst,0)
            if abs(c)<.15 and q>.5: tl=np.polyfit(t[(t>35)&(t<55)],lA[(t>35)&(t<55)],1)[0]; print(f'q {q:.2f} chi {c:+.2f} xf {xf:.3f} tau/M mine {tau:.2f} waveform {-1/tl:.2f} rms lnA {np.std(ra.fun):.4f} phi {np.std(rp.fun):.4f}') if q in qs[[0,3]] else None
    E=np.array(E);C=np.array(C);B=basis(E,C,deg);s=lambda Y,B=B: np.linalg.lstsq(B,np.array(Y),rcond=None)[0]; o=dict(x=x,deg=deg,clnA=s(LA),cphi=s(PH),cpar=s(PAR)); B2=basis(E,C,(4,5)); o['cmf']=np.linalg.lstsq(B2,np.array(MF),rcond=None)[0]; o['cxf']=np.linalg.lstsq(B2,np.array(XF),rcond=None)[0]
    rA=np.abs(B@o['clnA']-LA); rp=np.abs((B@o['cphi']-PH)/E[:,None]); m=(x>-3000)&(x<60); print(fn,'fit residual lnA max',rA[:,m].max().round(4),'phase max',rp[:,m].max().round(4),'95%',np.quantile(rp[:,m],.95).round(4),'par',np.abs(B@o['cpar']-PAR).max(0).round(3),'xf',np.abs(B2@o['cxf']-XF).max(),'missing start',worst,'%.0f s'%(time.time()-t0)); np.savez(D+'/'+fn,**o)
build(ls.IMRPhenomT,'table_T.npz')
if len(sys.argv)>1: build(ls.SEOBNRv4,'table_E.npz')
