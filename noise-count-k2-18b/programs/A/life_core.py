"""Small open emulator of the published 'N+X' search on MIRI-LRS transmission spectra.
Isothermal H2/He atmosphere, uniform mixing, slant optical depth tau = A P + B P^2 (B = H2 collisions), patchy grey cloud, 24 wavelength
points per bin, priors of Binet et al. 2026 table 10. Reference pressure is integrated analytically (it only shifts the level)."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import numpy as np, os, glob
from scipy.special import wofz, ndtr
from scipy.stats import qmc
R=ROOT
kB,mu_,G=1.380649e-23,1.66053907e-27,6.6743e-11; RE,ME,RS=6.371e6,5.972e24,6.957e8
PL={'K2-18b':dict(R=2.56,M=8.63,S=.44,base=['CH4','CO2'],rng=(5.7,11.9),T=(0,600)),
    'TOI-270d':dict(R=2.19,M=4.78,S=.38,base=['CH4','CO2','H2O'],rng=(5.4,11.0),T=(0,600)),
    'TOI-732c':dict(R=2.41,M=8.04,S=.38,base=['CH4','CO2','H2O','CO'],rng=(5.7,11.9),T=(0,600))}
MW=dict(CH4=16.04,CO2=44.01,H2O=18.015,CO=28.01)
# ---------- line lists -> cross sections (296 K, 10 mbar)
GRID=np.arange(820,2030,.002)
PLINE=.01
def lbl(files,m,p=None,T=296.,grid=None,cache=None):
    grid=GRID if grid is None else grid; p=PLINE if p is None else p
    if cache and os.path.exists(cache): return np.load(cache)
    out=np.zeros(len(grid)); dv=grid[1]-grid[0]; nu=[];S=[];g=[]
    for f in files:
        for l in open(f):
            if len(l)<60: continue
            nu.append(float(l[3:15]));S.append(float(l[15:25]));g.append(float(l[35:40]))
    nu,S,g=map(np.array,(nu,S,g)); hist=np.zeros(len(grid)); i=np.round((nu-grid[0])/dv).astype(int); ok=(i>=0)&(i<len(grid)); np.add.at(hist,i[ok],S[ok])
    gm=np.average(g,weights=S)*p; seg=int(100/dv); h=int(25/dv)
    for a in range(0,len(grid),seg):
        b=min(a+seg,len(grid)); nu0=grid[(a+b)//2]; sD=nu0/2.99792458e8*np.sqrt(kB*T/(m*mu_)); x=np.arange(-h,h+1)*dv
        k=np.real(wofz((x+1j*gm)/(sD*np.sqrt(2))))/(sD*np.sqrt(2*np.pi)); n=b-a+2*h; L=1<<int(np.ceil(np.log2(n+1)))
        c=np.fft.irfft(np.fft.rfft(hist[a:b],L)*np.fft.rfft(k,L),L)[:n]; lo=a-h; s0=max(0,-lo); e=min(n,len(grid)-lo); out[lo+s0:lo+e]+=c[s0:e]
    out=np.maximum(out,1e-30).astype(np.float32)
    if cache: np.save(cache,out)
    return out
# ---------- NIST vapour spectra (JCAMP), relative absorbance
def jcamp(f):
    h={};Y=[];on=False
    for l in open(f,encoding='latin-1'):
        l=l.strip()
        if l.startswith('##'):
            k,_,v=l[2:].partition('='); on=k=='XYDATA'; h[k.strip()]=v.strip(); continue
        if on and l:
            t=l.replace('-',' -').split(); Y.append((float(t[0]),[float(q) for q in t[1:]]))
    xf,yf=float(h.get('XFACTOR',1)),float(h.get('YFACTOR',1)); y=np.concatenate([q for _,q in Y])*yf; x=np.linspace(float(h['FIRSTX']),float(h['LASTX']),len(y))
    if 'MICRO' in h.get('XUNITS','').upper(): x=1e4/x
    u=h.get('YUNITS','').upper()
    if 'TRANS' in u: y=-np.log10(np.clip(y,1e-3,None))
    o=np.argsort(x); return x[o],y[o],h
def nist(cas,nu):
    x,y,h=jcamp(R+f'data/nist/{cas}.jdx')
    if x[0]>845 or x[-1]<1990: return None
    dx=np.median(np.diff(x))
    if dx>=3.5: y=y-np.percentile(y[(x>830)&(x<2600)],3)
    else:   # old digitised charts: drifting zero line, removed as the smoothed lower envelope of +-120 cm-1
        from scipy.ndimage import minimum_filter1d, uniform_filter1d
        k=int(240/dx); y=y-uniform_filter1d(minimum_filter1d(uniform_filter1d(y,max(1,int(6/dx))),k),k)
    m=(x>820)&(x<2030); pk=y[m].max()
    if pk<=0: return None
    return 3e-19*np.interp(nu,x,np.maximum(y/pk,1e-3))
def fig3(tag,nu,H25,floor):  # exp of the plotted depth
    d=np.genfromtxt(R+f'data/fig3_{tag}.csv',delimiter=','); d=d[d[:,1]<3000]; w=1e4/nu; return np.exp((np.interp(w,d[:,0],d[:,1])-floor)/H25)
# ---------- effective height table
UA=np.arange(-30,42,.25); UB=np.arange(-45,60,.25)
def table():
    c=R+'data/G.npy'
    if os.path.exists(c): return np.load(c)
    u=np.arange(0,70,.05)+.025; T=np.empty((len(UA),len(UB)),np.float32); ea=np.exp(np.minimum(UA[:,None]-u,60)); eb=np.exp(np.minimum(UB[:,None]-2*u,60))
    for i in range(len(UA)): T[i]=(1-np.exp(-(ea[i]+eb))).sum(1)*.05
    np.save(c,T); return T
GT=table()
def Gf(a,b):
    i=np.clip((a-UA[0])/.25,0,len(UA)-1.001); j=np.clip((b-UB[0])/.25,0,len(UB)-1.001); i0=i.astype(np.int32); j0=j.astype(np.int32); f=(i-i0).astype(np.float32); g=(j-j0).astype(np.float32)
    T=GT.ravel(); n=GT.shape[1]; k=i0*n+j0
    return T[k]*(1-f)*(1-g)+T[k+n]*f*(1-g)+T[k+1]*(1-f)*g+T[k+n+1]*f*g
def cia(nu):
    """H2-H2 plus He, cm^5 per H2 pair, 300 K; smooth, approximate values read from the published room-temperature curves; tested by CIAF=0.1 and 10"""
    n=np.array([830,950,1100,1300,1550,1800,2030.]); k=np.array([4.5e-45,3e-45,2.2e-45,9e-46,2.2e-46,6e-47,2.5e-47]); return CIAF*np.exp(np.interp(nu,n,np.log(k)))
CIAF=1.
def load(pl,s):
    d=np.genfromtxt(R+f'data/spec_{pl}_{s}.csv',delimiter=',',skip_header=1); lo,hi=PL[pl]['rng']; return d[(d[:,0]>=lo)&(d[:,0]<=hi)]
class Planet:
    def __init__(s,pl,N=8192,seed=1,nsub=24,base=None,T=None,lim=None,bins=None):
        q=PL[pl]; s.q=q; s.base=base or q['base']; s.Rp=q['R']*RE; s.Rs=q['S']*RS; s.g=G*q['M']*ME/s.Rp**2
        d=load(pl,'JExoRES') if bins is None else bins; s.wl=d[:,0]; s.nb=len(d); rs=np.random.default_rng(7)
        ch4=lbl([R+'data/hitran/ch4_mir.par'],16.04,cache=R+f'data/xs{PLINE}_CH4.npy'); nu=[]
        for w,h in d[:,:2]:
            e=1e4/np.linspace(w+h,w-h,7)
            for a,b in zip(e[:-1],e[1:]):
                i0,i1=int((a-820)/.002),int((b-820)/.002); o=np.argsort(ch4[i0:i1])+i0; k=len(o)
                nu+= [GRID[o[int((c+rs.random())/4*k)]] for c in range(4)]
        s.nu=np.array(nu); s.ix=np.round((s.nu-820)/.002).astype(int); s.ns=24
        nd=4+len(s.base); U=qmc.Sobol(nd,seed=seed).random(N); T0,T1=T or q['T']
        s.T=np.maximum(T0+U[:,0]*(T1-T0),5.); s.lPc=np.log(10.)*(-6+7*U[:,1]); s.phi=U[:,2]; s.wX=10**(-11+11*U[:,3]); s.wb=10**(-11+11*U[:,4:]); s.N=N
        s.xs={b:XS(b,s) for b in s.base}; s.kc=cia(s.nu)
    def depth(s,sig=None,mw=None,wX=None,chunk=4096):
        """model depths (ppm at Pref = 1 bar), slope with ln Pref, allowed; row blocks keep the memory small"""
        full={k:getattr(s,k) for k in('T','lPc','phi','wX','wb','N')}; o=[]
        for i in range(0,full['N'],chunk):
            for k in('T','lPc','phi','wX','wb'): setattr(s,k,full[k][i:i+chunk])
            s.N=len(s.T); o.append(s._depth(sig,mw,None if wX is None else wX[i:i+chunk]))
        for k,v in full.items(): setattr(s,k,v)
        return tuple(np.concatenate([q[j] for q in o]) for j in range(3))
    def _depth(s,sig=None,mw=None,wX=None):
        wX=s.wX if wX is None else wX
        if sig is None: wX=0*s.wX; mw=1.
        tot=s.wb.sum(1)+wX; ok=tot<1; h=np.where(ok,1-tot,1e-3); inv=h/2.304+sum(s.wb[:,i]/MW[b] for i,b in enumerate(s.base))+wX/mw; mu=1/inv; H=kB*s.T/(mu*mu_*s.g)
        so=sum((s.wb[:,i]*mu/MW[b])[:,None]*s.xs[b][None,:] for i,b in enumerate(s.base))
        if sig is not None: so=so+(wX*mu/mw)[:,None]*sig[None,:]
        XH=h*mu/2.304; n1=1e5/(kB*s.T)*1e-6  # cm^-3 at 1 bar
        path=np.sqrt(2*np.pi*s.Rp*H)*100
        la=np.log(so)+np.log(n1*path)[:,None]            # ln tau(1 bar), lines
        lb=np.log(s.kc)[None,:]+np.log((n1*XH)**2*path/np.sqrt(2))[:,None]
        l10=np.log(10.); xe=l10*0+0
        clear=Gf((la+l10).astype(np.float32),(lb+2*l10).astype(np.float32))-l10       # ln(1 bar/P_eff)
        pc=s.lPc[:,None]; cl=Gf((la+pc).astype(np.float32),(lb+2*pc).astype(np.float32))-pc
        top=6*l10; D=[]
        a=(H/s.Rp)[:,None]
        for x in (clear,cl):
            x=np.minimum(x,top)-l10*0; z=a*x; z=z/(1-np.minimum(z,.5)); D.append(((1+z)**2).reshape(s.N,s.nb,s.ns).mean(2))
        d=(s.Rp/s.Rs)**2*1e6*(s.phi[:,None]*D[1]+(1-s.phi[:,None])*D[0])
        sl=(s.Rp/s.Rs)**2*1e6*2*H/s.Rp   # ppm per e-fold of Pref; level(Pref)=d+sl*ln(Pref/1bar)
        return d,sl,ok
def pre(m,e):
    """weights and centred models for one error vector"""
    d,sl,ok=m; w=1/e**2; W=w.sum(); mb=(d*w).sum(1)/W; c=(d-mb[:,None]); return dict(c=(c*w).astype(np.float32),q=(c*c*w).sum(1),mb=mb,sl=sl,ok=ok,W=W,w=w)
def lnZ(D,P):
    """D: K x nb spectra. returns ln evidence (constant terms dropped, same for all models)"""
    w,W=P['w'],P['W']; db=(D*w).sum(1)/W; C=D-db[:,None]; dq=(C*C*w).sum(1); s=1/np.sqrt(W)
    f4=np.float32; lo=((P['mb']-6*np.log(10)*P['sl'])/s).astype(f4); hi=((P['mb']+np.log(10)*P['sl'])/s).astype(f4); out=np.empty(len(D)); K=max(64,int(512*8192/len(P['mb']))); dbs=(db/s).astype(f4)
    lf=np.log(np.sqrt(2*np.pi)*s/np.maximum(np.log(10)*7*P['sl'],1e-9))-.5*P['q']; lf=np.where(P['ok'],lf,-1e9).astype(f4); no=np.log(P['ok'].sum())
    for i in range(0,len(D),K):
        l=C[i:i+K].astype(f4)@P['c'].T; l+=lf[None,:]
        x=dbs[i:i+K,None]; f=np.clip(.5+(hi[None,:]-x)*.4,0,1)*np.clip(.5+(x-lo[None,:])*.4,0,1)   # uniform prior of the level, edges as a ramp
        mx=l.max(1); l-=mx[:,None]; np.exp(l,out=l); l*=f; out[i:i+K]=mx+np.log(l.sum(1,dtype=float)+1e-300)-.5*dq[i:i+K]-no
    return out
XF={}
def XS(b,s):
    F=dict(CH4=(['ch4_mir'],16.04),CO2=(['iso7'],44.),H2O=(['iso1'],18.),CO=(['iso26'],28.))
    f,m=F[b]; f=[R+f'data/hitran/{x}.par' for x in f]
    if b=='CO': return np.full(len(s.nu),1e-29)
    return np.maximum(lbl(f,m,cache=R+f'data/xs{PLINE}_{b}.npy')[s.ix],1e-29).astype(float)
