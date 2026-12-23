"""Program B, written for the critical check. ref_life.py PLANET VARIANT(gas|flat|slope) K
Physics by hand: for an isothermal atmosphere with constant cross sections the depth is D0 + A*mean_in_bin ln(kappa), kappa = cloud + H2 haze of collisions + sum w*sigma; A = 2 Rp H/Rs^2 <-> temperature.
D0 (any value) and A (uniform 0..Amax, i.e. uniform temperature) are integrated exactly; the abundances by 1024 Sobol points. No line of program A is used; its digitised spectra are."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import csv,sys,os,time,re,numpy as np
from scipy.special import ndtr
from scipy.stats import qmc
from scipy.signal import fftconvolve
R=ROOT; D=R+'data/'; f4=np.float32
P0={'K2-18b':(2.56,8.63,.44,600,('CH4','CO2'),(5.7,11.9)),'TOI-270d':(2.19,4.78,.38,600,('CH4','CO2','H2O'),(5.4,11.)),'TOI-732c':(2.41,8.04,.38,600,('CH4','CO2','H2O'),(5.7,11.9)),
    'GJ1214b':(2.73,8.41,.22,1500,('CO2',),(5,12)),'L168-9b':(1.39,4.07,.60,1500,('CO2',),(5.1,11.95)),'GJ367b':(.68,.63,.46,3000,('CO2',),(5,12))}
def rd(f): return np.array([[float(x) for x in r] for r in list(csv.reader(open(D+f)))[1:]])
def spectra(p):
    lo,hi=P0[p][5]; o=[]
    for s in (('JExoRES','JexoPipe') if p[0]+p[1] in('K2','TO') else ('one',)): d=rd(f'spec_{p}_{s}.csv'); o.append(d[(d[:,0]>lo)&(d[:,0]<hi)])
    return o
GR=np.arange(815.,2010.,.004)
def lines(files,name):   # own line sum: Lorentz lines at 0.1 bar, natural abundance, 296 K
    c=R+f'B/lab/own_{name}.npy'
    if os.path.exists(c): return np.load(c)
    n,s,g=[],[],[]
    for f in files:
        for l in open(D+f'hitran/{f}.par'):
            try: a,b,h=float(l[3:15]),float(l[15:25]),float(l[35:40])
            except ValueError: continue
            if 815<a<2010: n.append(a);s.append(b);g.append(h)
    if not n: return None
    n,s,g=map(np.array,(n,s,g)); w=max(.1*np.average(g,weights=s),.004); H=np.histogram(n,bins=np.r_[GR-.002,GR[-1]+.002],weights=s)[0]; x=np.arange(-6250,6251)*.004; y=np.maximum(fftconvolve(H,w/np.pi/(x*x+w*w),'same'),1e-31).astype(f4); np.save(c,y); return y
def chart(f,peak=3e-19):   # own reading of a JCAMP chart
    t=open(f,encoding='latin-1').read(); k=lambda n,d=None:(re.search(rf'##{n}=\s*([^\r\n]*)',t) or [0,d])[1]; b=t.split('##XYDATA',1)[1].split('\n',1)[1].split('##')[0]; Y=[]
    for l in b.splitlines(): Y+=[float(v) for v in re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?',re.sub(r'(?<=\d)-',' -',l))[1:]]
    y=np.array(Y)*float(k('YFACTOR','1') or 1); x=np.linspace(float(k('FIRSTX')),float(k('LASTX')),len(y))
    if 'MICRO' in k('XUNITS','').upper(): x=1e4/x
    if 'TRANS' in k('YUNITS','').upper(): y=-np.log10(np.clip(y/(100. if y.max()>2 else 1.),1e-3,None))
    o=np.argsort(x); x,y=x[o],y[o]; m=(x>835)&(x<1960)
    if x[0]>870 or x[-1]<1850 or m.sum()<100: return None
    y=y-np.percentile(y[m],5); q=y[m].max(); return x,np.maximum(y/q,1e-3)*peak
LI=dict(NH3=['iso45'],C2H2=['iso76'],HCN=['iso70'],OCS=['iso59','iso60'],H2CO=['iso64'],SO2=['iso42'],CH3Cl=['iso73','iso74'],PH3=['iso79'],N2O=['iso21'],H2S=['iso81'],Ethane=['iso78'],Ethylene=['iso90'],Methanol=['iso92'],Bromomethane=['iso93'],CS2=['iso131'],H2O=['iso1'])
M25=['DMS (own chart)','DMDS','CH3SH','CH3Cl','CS2','OCS','N2O','NH3','HCN','H2O','H2S','SO2','C2H2','Ethylene','Ethane','PH3','Methanol']   # the 20 of Madhusudhan 2025 minus CH4, CO2 (baseline) and CO (no lines here)
def library(nu):
    ix=np.round((nu-815)/.004).astype(int); L={}
    x,y=chart(R+'B/lab/75183_0.jdx'); L['DMS (own chart)']=np.interp(nu,x,y)
    d=np.loadtxt(D+'tmpl_DMS.csv',delimiter=','); L['DMS (authors figure)']=np.maximum(np.interp(nu,d[:,0],d[:,1]),1e-3*d[:,1].max())
    for n,f in LI.items():
        s=lines(f,n)
        if s is not None: L[n]=s[ix].astype(float)
    sys.path.insert(0,R+'A'); from life_molecules import S   # list of names and CAS numbers only
    al={'Dimethyl disulfide':'DMDS','Methanethiol':'CH3SH'}
    for n,c in S.items():
        f=D+f'nist/{c}.jdx'
        if n in('Dimethyl sulfide','Chloromethane','Ethane','Ethylene','Methanol','Bromomethane') or not os.path.exists(f): continue
        try: q=chart(f)
        except Exception: q=None
        if q is not None: L[al.get(n,n)]=np.interp(nu,*q)
    return L
class Search:
    def __init__(s,p,variant,N=1024,seed=5,bins=None,errs=None):
        rp,mp,rs,Tm,base,_=P0[p]; S=spectra(p); s.S=S; s.w,s.h=S[0][:,0],S[0][:,1]; s.n=len(s.w); s.m=40; r=np.random.default_rng(17)
        s.nu=np.concatenate([np.sort(r.uniform(1e4/(w+h),1e4/(w-h),s.m)) for w,h in zip(s.w,s.h)]); g=6.674e-11*mp*5.972e24/(rp*6.371e6)**2; s.Amax=2e6*rp*6.371e6*(1.381e-23*Tm/(2.3*1.661e-27*g))/(rs*6.957e8)**2
        U=qmc.Sobol(5,seed=seed).random(N); s.base=() if variant in('flat','slope') else base; ix=np.round((s.nu-815)/.004).astype(int); F=dict(CH4=['ch4_mir'],CO2=['iso7'],H2O=['iso1'])
        s.cl=10**(-28+6.5*U[:,0]); s.W=10**(-9+8.7*U[:,1:4]); s.wx=10**(-9+8.7*U[:,4]); cia=np.exp(np.interp(s.nu,[815,1000,1300,1600,2010],np.log([4e-26,2e-26,8e-27,2e-27,4e-28])))
        s.K0=(s.cl[:,None]+cia[None,:]+sum(s.W[:,i][:,None]*lines(F[b],b)[ix][None,:] for i,b in enumerate(s.base))).astype(f4) if s.base else (s.cl[:,None]+cia[None,:]).astype(f4); s.N=N; s.variant=variant; s.flat=variant in('flat','slope')
    def tmpl(s,sig=None):
        k=s.K0 if sig is None else s.K0+(s.wx[:,None]*sig[None,:]).astype(f4); return np.log(k).reshape(s.N,s.n,s.m).mean(2)
    def ev(s,t,Y,e):
        """ln evidence relative to 'no features' and best chi2 gain, for spectra Y (K x n)"""
        B=np.stack([np.ones(s.n)]+([s.w-s.w.mean()] if s.variant=='slope' else []),1)/e[:,None]; Q,_=np.linalg.qr(B); X=t/e; X=X-(X@Q)@Q.T; y=Y/e; y=y-(y@Q)@Q.T
        b=np.maximum((X*X).sum(1),1e-12).astype(f4)[None,:]; a=(y.astype(f4)@X.T.astype(f4)); mu=a/b; r=np.sqrt(b); lo=-mu*r; hi=(s.Amax-mu)*r
        I=np.where(lo>0,ndtr(-lo)-ndtr(-hi),ndtr(hi)-ndtr(lo)); l=.5*a*a/b+np.log(np.maximum(I,1e-30))+np.log(np.sqrt(2*np.pi)/r/s.Amax); mx=l.max(1); z=mx+np.log(np.exp(l-mx[:,None]).mean(1)); A=np.clip(mu,0,s.Amax); return z,(2*A*a-A*A*b).max(1),l,A
    def run(s,sets,errs,lib):
        out={}; b0=[s.ev(s.tmpl(),Y,e)[:2] if not s.flat else (np.zeros(len(Y)),np.zeros(len(Y))) for Y,e in zip(sets,errs)]; o=np.empty((2,len(sets),len(lib),len(sets[0])),f4)
        for j,(n,sig) in enumerate(lib.items()):
            t=s.tmpl(sig)
            for i,(Y,e) in enumerate(zip(sets,errs)):
                for c in range(0,len(Y),2000): z,g,_,_=s.ev(t,Y[c:c+2000],e); o[0,i,j,c:c+2000]=z-b0[i][0][c:c+2000]; o[1,i,j,c:c+2000]=g-b0[i][1][c:c+2000]
        return o
def ar(z,phi):
    z=z.copy()
    for j in range(1,z.shape[-1]): z[...,j]=phi*z[...,j-1]+np.sqrt(1-phi*phi)*z[...,j]
    return z
F2=.51   # between-team scatter in units of the quoted variance (ref_noise2.log)
NULLS=['quoted','x1.2','x1.3','team','team+corr','corr0.3','corr0.15']
def fakes(s,K,null,rng):
    S=s.S; e=[x[:,3] for x in S]; y0=S[0][:,2]; one=len(S)==1
    if s.flat: T=np.full((K,s.n),np.average(y0,weights=1/e[0]**2))
    else:
        t=s.tmpl(); z,g,l,A=s.ev(t,y0[None,:],e[0]); w=np.exp(l[0]-l[0].max()); i=rng.choice(s.N,K,p=w/w.sum()); T=A[0][i][:,None]*t[i]; W=1/e[0]**2; T=T-((T-y0)@W/W.sum())[:,None]
    if one: rho=1.
    else: d=S[0][:,2]-S[1][:,2]; v=e[0]**2+e[1]**2; d=d-(d/v).sum()/(1/v).sum(); rho=1-(d*d/v).sum()/(s.n-1)
    z=rng.standard_normal((4,K,s.n)); f={'x1.2':1.2,'x1.3':1.3}.get(null,1.); q=np.sqrt(F2) if null[:4]=='team' else 0.
    if null[:4]=='corr': z=ar(z,float(null[4:]))
    if null=='team+corr': z[3]=ar(z[3],.2)
    return [T+f*ei*(np.sqrt(rho)*z[0]+np.sqrt(1-rho)*z[1+i])+q*ei*z[3] for i,ei in enumerate(e)]
if __name__=='__main__':
    p,var,K=sys.argv[1],sys.argv[2],int(sys.argv[3]); nulls=sys.argv[4].split(',') if len(sys.argv)>4 else NULLS; t0=time.time(); print('START',p,var,K,nulls,time.ctime(),flush=True)
    s=Search(p,var); lib=library(s.nu); lib={k:v for k,v in lib.items() if not(k in s.base)}; lib={k:v for k,v in lib.items() if k in('DMS (own chart)','DMS (authors figure)','DMDS')} if 'dms' in sys.argv else lib; rng=np.random.default_rng(20261224+len(p)); e=[x[:,3] for x in s.S]; F=[fakes(s,K,n,rng) for n in nulls]; sets=[np.concatenate([x[2][None,:] if 0 else s.S[i][None,:,2]]+[f[i] for f in F]) for i in range(len(s.S))]
    o=s.run(sets,e,lib); np.savez(R+f'B/lab/run_{p}_{var}{"_dms" if "dms" in sys.argv else ""}.npz',o=o,names=np.array(list(lib)),nulls=np.array(nulls),K=K); m=o.min(1); print('RESULT',p,var,'molecules',len(lib),'columns',o.shape[-1],'finite',bool(np.isfinite(o).all()),'Amax %.0f ppm'%s.Amax,'%.0f s'%(time.time()-t0),time.ctime(),flush=True)
