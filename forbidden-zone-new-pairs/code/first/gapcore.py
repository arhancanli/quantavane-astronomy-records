# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# lane forbidden, program 1: conditional test of m2 given m1 and of chi_eff given m1, models = the released fits of Tong et al. (zenodo 18222409), untouched
import sys,json,numpy as np,h5py
from numpy import log,exp
NL=1000; EDGE=44.0; CMIN=28.0; W=0.47
def draws(n,seed):
    f=h5py.File(W_+f'fits/transition_spin_powerlaw1peak2_{n}_result.hdf5','r')['posterior']; ks=[k for k in ('alpha','beta','gap_low','gap_width','lam_0','lam_1','mpp_2','sigpp_2','mlow_1','mu_chi_eff_low','log_sigma_chi_eff_low','m_t') if k in (list(f) if hasattr(f,'keys') else f.dtype.names)]
    d={k:np.asarray(f[k],float) for k in ks}; i=np.random.default_rng(seed).choice(len(d['beta']),NL,replace=False); return {k:v[i] for k,v in d.items()}
G=draws('m2gap_fixed_identical',1); N=draws('nogap',2)
# --- sensitive volume from the official O4 injections (O4b+c): smooth fit in (ln M, q)
def zpop(z,lam=3.1):
    zz=np.linspace(0,3.5,3501); E=np.sqrt(.3065*(1+zz)**3+.6935); dc=np.concatenate([[0],np.cumsum((1/E[1:]+1/E[:-1])/2*(zz[1]-zz[0]))]); return np.interp(z,zz,dc**2/E)*(1+z)**(lam-1)
def vtfit():
    a=np.load(W_+'inj.npz',allow_pickle=False); x=a['x']; c={k:x[:,i] for i,k in enumerate(a['cols'])}
    far=np.nanmin(np.where(np.stack([c[k] for k in('gstlal_far','mbta_far','pycbc_far','cwb-bbh_far')])>=0,np.stack([c[k] for k in('gstlal_far','mbta_far','pycbc_far','cwb-bbh_far')]),np.nan),0)
    ok=(far<=1)&(c['time_geocenter']>1396417050)&(c['mass1_source']>18)&(c['mass2_source']>5)&(c['mass1_source']<260)
    w=c['weights']*zpop(c['z'])*exp(-c['lnpdraw_mass1_source']-c['lnpdraw_mass2_source_GIVEN_mass1_source']-c['lnpdraw_z'])
    m1,m2,w=c['mass1_source'][ok],c['mass2_source'][ok],w[ok]; e1=log(np.geomspace(18,260,12)); eq=np.linspace(.05,1,8); H,_,_=np.histogram2d(log(m1),m2/m1,[e1,eq],weights=w); H2,_,_=np.histogram2d(log(m1),m2/m1,[e1,eq],weights=w*w); n,_,_=np.histogram2d(log(m1),m2/m1,[e1,eq])
    X,Y=np.meshgrid((e1[1:]+e1[:-1])/2,(eq[1:]+eq[:-1])/2,indexing='ij'); g=n>=8; dens=H[g]/exp(2*X[g]); s=np.sqrt(H2[g])/H[g]   # d(ln m1)dq = dm1 dm2 / m1^2
    f=lambda X,Y:np.stack([np.ones_like(X),X,X*X,X**3,log(Y),log(Y)**2,X*log(Y)],-1); A=f(X[g],Y[g])/s[:,None]; co=np.linalg.lstsq(A,log(dens)/s,rcond=None)[0]; res=(log(dens)-f(X[g],Y[g])@co)
    return co,f,int(ok.sum()),float(np.sqrt(np.mean((res/np.hypot(s,.0))**2)))
CO,FF,NFOUND,CHI=vtfit(); VTREF=float(FF(log(60.),np.array(.7))@CO)
def lvt(m1,m2):
    X=np.clip(log(m1),log(18),log(260)); Y=np.clip(m2/m1,.08,1); X,Y=np.broadcast_arrays(X,Y); return FF(X,Y)@CO-VTREF
M1=np.geomspace(15,300,160); M2=np.geomspace(3,300,700); LM1=log(M1); LM2=log(M2); dl=LM2[1]-LM2[0]
VTG=exp(lvt(M1[:,None],M2[None,:]))
def cum(beta):  # cumulative over m2 up to m1 -> function of upper limit
    y=M2**(beta+1)*VTG*dl; return np.concatenate([np.zeros((len(M1),1)),np.cumsum((y[:,1:]+y[:,:-1])/2,1)],1)
def upto(C,u): # C[m1,:] at m2=u(m1)
    p=np.clip((log(np.clip(u,3,300))-LM2[0])/dl,0,len(M2)-1.001); i=p.astype(int); r=p-i; j=np.arange(len(M1)); return C[j,i]*(1-r)+C[j,i+1]*r
def Btab(b,lo=None,hi=None):
    out=np.zeros((len(b),len(M1)))
    for k in range(len(b)):
        C=cum(b[k]); T=upto(C,M1); out[k]=T if lo is None else upto(C,np.minimum(lo[k],M1))+np.maximum(0,T-upto(C,np.maximum(np.minimum(hi[k],M1),np.minimum(lo[k],M1))))*(M1>lo[k])
    return out
GLO=G['gap_low']; GHI=G['gap_low']+G['gap_width']; BG=Btab(G['beta'],GLO,GHI); BN=Btab(N['beta'])
def pm1(d,m): # released primary mass law above 15 Msun (peak at 10 left out), mean over draws
    o=0
    for k in range(0,NL,4):
        a,l=d['alpha'][k],d['mlow_1'][k]; pl=(a-1)/(l**(1-a)-300**(1-a))*m**-a; o=o+d['lam_0'][k]*pl+(1-d['lam_0'][k]-d['lam_1'][k])*exp(-.5*((m-d['mpp_2'][k])/d['sigpp_2'][k])**2)/d['sigpp_2'][k]/2.5066
    return o/(NL/4)
bm=float(np.median(N['beta'])); H1=pm1(N,M1)*upto(cum(bm),M1)/((M1**(bm+1)-3**(bm+1))/(bm+1)); H1/=np.trapezoid(H1,M1); BNm=Btab(np.array([bm]))[0]
GL,GH=float(np.median(GLO)),float(np.median(GHI))
def ip(m1):
    p=np.clip((log(m1)-LM1[0])/(LM1[1]-LM1[0]),0,len(M1)-1.001); i=p.astype(int); return i,(p-i)
def zvec(m1,m2,w):
    """samples of the mass likelihood with weights w (prior divided out). returns Z(Lambda) for gap and no gap, share in the gap under the no-gap model, share m1 above EDGE"""
    k=(m1>15)&(m2>3)&(m1<299)&(m2<=m1); n0=len(m1); m1,m2,w=m1[k],m2[k],w[k]; i,r=ip(m1); h=w*np.interp(m1,M1,H1); l2=log(m2)
    def Z(b,B,mask=None):
        q=exp(b[:,None]*l2[None,:])/(B[:,i]*(1-r)+B[:,i+1]*r); q*=h
        if mask is not None: return ((q*mask).sum(1)+.5*q.mean(1))/n0   # floor: half a sample of average weight
        return q.sum(1)/n0
    zg=Z(G['beta'],BG,(m2[None,:]<GLO[:,None])|(m2[None,:]>GHI[:,None])); zn=Z(N['beta'],BN)
    g=h*m2**bm/np.interp(m1,M1,BNm); ing=(m2>GL)&(m2<GH); return zg,zn,float((g*ing).sum()/g.sum()),float((g*(m1>GL)).sum()/g.sum())
def whole(f,*a,n=4000):
    # any function of samples that returns (vectors..., numbers), applied to ALL rows in pieces of n and averaged
    k=len(a[0]); c=[(i,min(i+n,k) if k-i>=1.5*n else k) for i in range(0,k,n) if k-i>=n/2 or i==0]; z=[f(*[x[i:j] for x in a]) for i,j in c]; w=np.array([j-i for i,j in c],float); w/=w.sum(); return tuple(sum(v*y[m] for v,y in zip(w,z)) for m in range(len(z[0])))
def ess(L): p=exp(L-L.max()); return p.sum()**2/(p*p).sum()
def lme(L): return L.max()+log(np.mean(exp(L-L.max())))
def oddsA(ZG,ZN): # arrays events x draws
    a,b=log(ZG+1e-300).sum(0),log(ZN+1e-300).sum(0); return lme(a)-lme(b),ess(a),ess(b),float((log(ZG.mean(1))-log(ZN.mean(1))).sum())
# --- chi_eff
QG=np.linspace(.05,1,20); CE=np.linspace(-1,1,81); _r=np.random.default_rng(3); _a=_r.uniform(0,.99,(2,400000))*_r.uniform(-1,1,(2,400000)); PC=np.stack([np.histogram((_a[0]+q*_a[1])/(1+q),CE,density=True)[0] for q in QG])
def lpchi(c,q):
    a=np.clip((q-QG[0])/(QG[1]-QG[0]),0,18.999); i=a.astype(int); r=a-i; j=np.clip((c+1)/(CE[1]-CE[0])-.5,0,78.999); k=j.astype(int); s=j-k
    return (PC[i,k]*(1-r)+PC[i+1,k]*r)*(1-s)+(PC[i,k+1]*(1-r)+PC[i+1,k+1]*r)*s+1e-3
def spinvec(m1,m2,c,w,ze):
    """claim Eq.(7) against the same two shapes mixed without regard to mass; ze = NL draws of the wide share"""
    k=(m1>15)&(m2>3)&(m1<299)&(m2<=m1); m1,m2,c,w=m1[k],m2[k],c[k],w[k]; g=w*np.interp(m1,M1,H1)*m2**bm/np.interp(m1,M1,BNm)/lpchi(c,m2/m1); g/=g.sum()
    nm=lambda d:exp(-.5*((c[None,:]-d['mu_chi_eff_low'][:,None])/10**d['log_sigma_chi_eff_low'][:,None])**2)/10**d['log_sigma_chi_eff_low'][:,None]/2.50663
    U=(abs(c)<W)/(2*W)+1e-3; up=m1[None,:]>GLO[:,None]; cl=((np.where(up,U[None,:],nm(G)+1e-3))*g).sum(1); nn=nm(N)+1e-3; bl=((ze[:,None]*U[None,:]+(1-ze[:,None])*nn)*g).sum(1); return cl,bl,(nn*g).sum(1),float((U*g).sum())
# --- event table (medians and 90 per cent errors of the open catalogue)
def table(cats,far=1.0):
    s={}
    for x in json.load(open(D_+'events.json')):
        if x['catalog'] in cats: s[(x['name'],)]=x if (x['name'],) not in s or x['version']>=s[(x['name'],)]['version'] else s[(x['name'],)]
    o=[]
    for (n,),x in sorted(s.items()):
        p={q['name']:q for q in x['default_parameters']}
        if 'far' not in p or p['far']['best']>far or 'mass_1_source' not in p: continue
        v=lambda k:(p[k]['best'],abs(p[k]['lower_error'] or 0),abs(p[k]['upper_error'] or 0)) if k in p and p[k]['best'] is not None else (np.nan,)*3
        o.append(dict(name=n,cat=x['catalog'],far=p['far']['best'],m1=v('mass_1_source'),m2=v('mass_2_source'),M=v('total_mass_source'),chi=v('chi_eff'),z=v('redshift'),snr=v('network_matched_filter_snr')[0]))
    return [e for e in o if e['m2'][0]>3]
def errs(e):
    s=[(e[k][1]+e[k][2])/2/1.645 for k in('m1','m2','M')]; rho=np.clip((s[2]**2-s[0]**2-s[1]**2)/(2*s[0]*s[1]+1e-9),-.95,.95); return s[0]/e['m1'][0],s[1]/e['m2'][0],float(rho),(e['chi'][1]+e['chi'][2])/2/1.645
def pseudo(l1,l2,ch,er,n,rng):
    """samples of a Gaussian likelihood in ln m1, ln m2, chi_eff around the observed centre; weight = jacobian to dm1 dm2"""
    s1,s2,rho,sc=er; a=rng.normal(size=(3,n)); x=l1+s1*a[0]; y=l2+s2*(rho*a[0]+np.sqrt(1-rho**2)*a[1]); return exp(x),exp(y),np.clip(ch+sc*a[2],-.999,.999),exp(x+y)
OLD=('GWTC-2.1-confident','GWTC-3-confident','GWTC-4.0'); NEW=('GWTC-5.0','GWTC-6.0')
