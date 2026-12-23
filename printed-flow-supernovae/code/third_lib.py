"""Third program, written to attack the result, from the tables of the surveys. Shares no code with the first and the second.
Frames, matches: astropy. Power: Eisenstein-Hu 1998 no-wiggle, Planck 2018. Velocity covariance: psi functions (Gorski 1988).
Likelihood: restricted (data projected on the null space of all nuisance columns). Scatter: restricted ML, neutral (LCDM covariance + free vector)."""
import os,numpy as np,pandas as pd,warnings
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.linalg import null_space,cho_factor,cho_solve
from scipy.optimize import minimize
warnings.filterwarnings('ignore')
B=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; D=B+'sources/'; os.makedirs(B+'work',exist_ok=True); c=299792.458; k5=5/np.log(10)
Om,Ob,h,ns,s8=.3111,.0490,.6766,.9665,.8102; f=Om**.55
gx=lambda l,b: SkyCoord(l=l*u.deg,b=b*u.deg,frame='galactic').cartesian.xyz.value.T
AX=gx(298.,-8.); VW=419*AX
zz=np.linspace(0,.4,40001); Hz=np.sqrt(Om*(1+zz)**3+1-Om); chi=np.concatenate([[0],np.cumsum(.5*(1/Hz[1:]+1/Hz[:-1])*np.diff(zz))])*c/100
def dist(z): return np.interp(z,zz,chi)
def Hof(z): return np.sqrt(Om*(1+z)**3+1-Om)
def modmu(zh,zc,v=0.):
    """distance modulus (h=1) at observed CMB redshift zc for an object with radial velocity v"""
    zcos=(1+zc)/(1+np.asarray(v)/c)-1; return 5*np.log10(dist(zcos)*(1+zh))+25
# power spectrum
def _P(k):
    th=2.7255/2.7; om=Om*h*h; ob=Ob*h*h; fb=Ob/Om; s=44.5*np.log(9.83/om)/np.sqrt(1+10*ob**.75); a=1-.328*np.log(431*om)*fb+.38*np.log(22.3*om)*fb**2
    G=Om*h*(a+(1-a)/(1+(.43*k*h*s)**4)); q=k*th**2/G; L=np.log(2*np.e+1.8*q); C=14.2+731/(1+62.5*q); return k**ns*(L/(L+C*q*q))**2
K=np.geomspace(2e-5,8,5000); dK=np.gradient(K); top=lambda x: 3*(np.sin(x)-x*np.cos(x))/x**3; PK=_P(K); PK*=s8**2/np.sum(dK*K**2*PK*top(8*K)**2/(2*np.pi**2)); A2=(100*f)**2/(2*np.pi**2)
def psi(win=1.,rmax=900.):
    r=np.concatenate([np.arange(0,60,.5),np.arange(60,rmax,4.)]); x=np.outer(r,K)+1e-9; j1x=np.where(x<1e-2,1/3-x*x/30,(np.sin(x)-x*np.cos(x))/x**3); j0=np.where(x<1e-3,1-x*x/6,np.sin(x)/x); g=A2*PK*dK*win
    return r,j1x@g,(j0-2*j1x)@g          # perpendicular, parallel
_r,_pp,_pl=psi()
def cov(n1,r1,n2=None,r2=None,tab=None):
    R,pp,pl=(_r,_pp,_pl) if tab is None else tab; n2=n1 if n2 is None else n2; r2=r1 if r2 is None else r2; ct=np.clip(n1@n2.T,-1,1); s2=r1[:,None]**2+r2[None]**2-2*np.outer(r1,r2)*ct; s=np.sqrt(np.maximum(s2,0)); ok=s>1e-6; s=np.where(ok,s,1)
    p=np.interp(np.where(ok,s,0),R,pp); q=np.interp(np.where(ok,s,0),R,pl); sa=(r1[:,None]*ct-r2[None])/s; sb=(r1[:,None]-r2[None]*ct)/s   # n2.shat, n1.shat with shat=(x1-x2)/s
    return p*(ct-sa*sb*ok)+q*sa*sb*ok
def covU(n,r,R=200.):
    rr,pp,pl=psi(top(K*R)); return n*np.interp(r,rr,pl)[:,None]
def varU(R=200.): return np.sum(A2*PK*dK*top(K*R)**2)/3
from scipy.special import spherical_jn,eval_legendre
def cov_ext(n,r,R=200.,lmax=8):
    """radial velocity covariance made only by matter outside radius R (all places inside): what a perfect galaxy map to R cannot know"""
    ct=np.clip(n@n.T,-1,1); C=0; x=np.minimum(r,R)/R
    for l in range(1,lmax+1): C=C+(l/(2*l+1))**2*np.outer(x,x)**(l-1)*(2*l+1)/(4*np.pi)*eval_legendre(l,ct)*(2/np.pi)*(100*f)**2*np.sum(dK*PK*spherical_jn(l-1,K*R)**2)
    return C
# samples
def samples(ztf_table='snia_data.csv',cf4_arcmin=2.,cf4_kms=600.,verbose=False):
    T=D+'ztfdr2/ztfsniadr2_lite/tables/'; base=pd.read_csv(T+'snia_data.csv',index_col=0).set_index('ztfname'); a=base.copy()
    if ztf_table!='snia_data.csv':
        e=pd.read_csv(T+'extra/'+ztf_table); e=e.set_index('ztfname' if 'ztfname' in e else e.columns[0]); cm=[q for q in ('t0','x0','x1','c','t0_err','x0_err','x1_err','c_err','cov_x0_x1','cov_x0_c','cov_x1_c') if q in e]; a=a.loc[a.index.intersection(e.index)]; a[cm]=e.loc[a.index,cm]
    hh=pd.read_csv(T+'globalhost_data.csv').set_index('ztfname'); a['mass']=hh['mass'].reindex(a.index); a['dlr']=hh['d_dlr'].reindex(a.index); a['gz']=hh['restframe_gz'].reindex(a.index)
    g=(a.sn_type=='snia-cosmo')&(a.lccoverage_flag==1)&(a.fitquality_flag==1)&a.x1.between(-3,3)&a.c.between(-.2,.3)&(a.x1_err<1)&(a.c_err<.1)&(a.t0_err<1)&(a.x0>0); a=a[g]; J=-2.5/np.log(10)/a.x0
    z=pd.DataFrame(dict(sv='ZTF',nm=a.index,ra=a.ra,de=a.dec,zh=a.redshift,ez=a.redshift_err,src=a.source,m=-2.5*np.log10(a.x0)+10.6,x1=a.x1,col=a.c,mass=a.mass,ebv=a.mwebv,t=a.t0,S00=(J*a.x0_err)**2,S11=a.x1_err**2,S22=a.c_err**2,S01=J*a.cov_x0_x1,S02=J*a.cov_x0_c,S12=a.cov_x1_c,dlr=a.dlr,pgc=np.nan))
    q=pd.read_csv(D+'hsf/salt_fits.dat',sep=r'\s+',comment='#'); hs=pd.DataFrame(dict(sv='HSF',nm=q.TNS_name.astype(str),ra=q.RA.values,de=q.Dec if 'Dec' in q else q.DEC,zh=q.z_hel,ez=q.e_z,src='hsf',m=q.DM,x1=0.,col=0.,mass=np.nan,ebv=q.MWebv,t=q.t0,S00=q.e_DM**2,S11=0.,S22=0.,S01=0.,S02=0.,S12=0.,dlr=np.nan,pgc=pd.to_numeric(q.PGC,errors='coerce')))
    p=pd.read_csv(D+'csp/B_all_noj21.csv',sep=r'\s+'); xy=pd.read_csv(D+'csp/csp_sncoords.csv').drop_duplicates('sn').set_index('sn'); p=p[(p['sample']=='CSPII')&(p.subtype=='Ia')&(p.st>.5)&(p.BV<.5)&(p.quality>.5)&p.sn.isin(xy.index)]
    cs=pd.DataFrame(dict(sv='CSP',nm=p.sn,ra=xy.snra.reindex(p.sn).values,de=xy.sndec.reindex(p.sn).values,zh=p.zhel,ez=1e-4,src='csp',m=p.Mmax,x1=p.st-1,col=p.BV,mass=p.m,ebv=p.EBVmw,t=np.nan,S00=p.eMmax**2,S11=p.est**2,S22=p.eBV**2,S01=0.,S02=p.covBV_M,S12=0.,dlr=np.nan,pgc=np.nan))
    t=pd.concat([z,hs,cs],ignore_index=True); t=t[np.isfinite(t.ra.astype(float))&np.isfinite(t.zh)].reset_index(drop=True); P=SkyCoord(t.ra.values*u.deg,t.de.values*u.deg); gal=P.galactic; t['l']=gal.l.deg; t['b']=gal.b.deg; n=gal.cartesian.xyz.value.T
    be=369.82/c; t['zc']=(1+t.zh)*(1+be*(n@gx(264.021,48.253)))/np.sqrt(1-be*be)-1
    Zp=SkyCoord(base.ra.values*u.deg,base.dec.values*u.deg); t['dup']=(t.sv!='ZTF')&(P.match_to_catalog_sky(Zp)[1].arcsec<5)
    g4=pd.read_csv(D+'cf4/snia_gal.tsv',sep='\t',comment='#').iloc[2:].apply(pd.to_numeric,errors='coerce').dropna(subset=['RAJ2000']); G=SkyCoord(g4.RAJ2000.values*u.deg,g4.DEJ2000.values*u.deg); i,j,_,_=G.search_around_sky(P,cf4_arcmin*u.arcmin); w=np.abs(t.zc.values[i]*c-g4.Vcmb.values[j])<cf4_kms; t['cf4']=np.isin(np.arange(len(t)),i[w]); t['cf4pgc']=t.pgc.isin(set(g4.PGC.dropna()))
    return t
def main(t,lo=.015,hi=.0678,sv=('ZTF','HSF','CSP'),src=('z_gal','hsf','csp'),ebv=.2,dedup=True):
    return t[(~t.cf4)&(t.zc>lo)&(t.zc<hi)&t.sv.isin(sv)&t.src.isin(src)&(t.ebv<ebv)&~(t.dup if dedup and 'ZTF' in sv else False)].reset_index(drop=True)
class Sky:
    """one sample: geometry, nuisance columns, scatter, hypotheses"""
    def __init__(s,t,extra=None,slope=True,grp=None,ss=200.,broken=False):
        s.t=t; s.N=len(t); s.n=gx(t.l.values,t.b.values); s.zc=t.zc.values; s.r=dist(s.zc); s.mu=modmu(t.zh.values,s.zc); s.F=k5*c*(1+s.zc)/(100*Hof(s.zc)*s.r)/c; s.y=t.m.values-s.mu; s.ss=ss
        X=[]; s.gr=(t.sv if grp is None else grp).values
        for v in pd.unique(s.gr):
            m=(s.gr==v)*1.; X.append(m); 
            if slope: X.append(m*(s.zc-.04)*50)
        for v in ('ZTF','CSP'):
            m=(t.sv==v).values*1.
            if m.sum(): X+=[m*t.x1,m*t.col,m*(np.where(t.mass.notna(),np.sign(t.mass-10)*.5,0) if v=='ZTF' else np.nan_to_num(t.mass-10.5))]; X+=[m*t.x1**2] if v=='CSP' else ([m*np.minimum(t.x1+.5,0)] if broken else [])
        s.X=np.array([np.asarray(q,float) for q in X]).T; s.X=s.X if extra is None else np.hstack([s.X,extra]); s.L=cov(s.n,s.r); s.FF=np.outer(s.F,s.F); s.al={'ZTF':(-.155,2.7),'CSP':(-.6,2.9),'HSF':(0,0)}; s.scatter()
    def meas(s):
        t=s.t; a=np.array([s.al.get(v,(0,0))[0] for v in t.sv]); b=np.array([s.al.get(v,(0,0))[1] for v in t.sv]); return np.maximum(t.S00+a*a*t.S11+b*b*t.S22-2*a*t.S01-2*b*t.S02+2*a*b*t.S12,1e-5).values+(k5*t.ez.fillna(0).values/s.zc)**2
    def scatter(s):
        """scatter per group by restricted ML with a free flow vector (neutral), diagonal 300 km/s"""
        s.out=np.zeros(s.N); s.sig={}
        for v in pd.unique(s.gr):
            m=s.gr==v; X=np.hstack([s.X[m],s.F[m,None]*s.n[m]]); X=X[:,np.abs(X).max(0)>0]; X=X[:,np.unique(np.round(X/np.linalg.norm(X,axis=0),9),axis=1,return_index=True)[1]]; me=s.meas()[m]; Q=np.linalg.qr(X)[0]
            def nl(x):
                w=1/(me+np.exp(2*x[0])+(300*s.F[m])**2); M=(X*w[:,None]).T@X; b=np.linalg.lstsq(M,X.T@(w*s.y[m]),rcond=None)[0]; e=s.y[m]-X@b; return .5*(w*e*e).sum()-.5*np.log(w).sum()+.5*np.linalg.slogdet((Q*w[:,None]).T@Q)[1]
            r=minimize(nl,[-2.],method='Nelder-Mead',options=dict(xatol=.003,fatol=.001)); s.sig[v]=float(np.exp(r.x[0])); s.out[m]=me+s.sig[v]**2
    def cN(s): return np.diag(s.out+(s.F*s.ss)**2)
    def basis(s): 
        if not hasattr(s,'Z'): s.Z=null_space(s.X.T)
        return s.Z
    def ll(s,mean_v,Cv,y=None):
        """restricted ln likelihood of a mean radial velocity field with velocity covariance Cv"""
        Z=s.basis(); y=s.y if y is None else y; e=Z.T@(y+s.F*mean_v); C=Z.T@(s.FF*Cv+s.cN())@Z; L=cho_factor(C,lower=True); return -.5*e@cho_solve(L,e)-np.log(np.diag(L[0])).sum()
    def printed(s,V=None,err=36.,R=200.):
        """mean and covariance of the claim: uniform vector, LCDM differences inside a sphere with known mean"""
        T=covU(s.n,s.r,R)/varU(R); return s.n@(VW if V is None else V),s.L-(varU(R)-err**2)*T@T.T
    def lnB(s,**k): m,C=s.printed(**k); return s.ll(m,C)-s.ll(0*m,s.L)
    def vec(s,cols,Cv,y=None):
        """GLS for velocity patterns (columns, km/s per unit) on top of nuisance; returns coefficients, covariance"""
        y=s.y if y is None else y; Z=s.basis(); G=-Z.T@(s.F[:,None]*cols); C=Z.T@(s.FF*Cv+s.cN())@Z; L=cho_factor(C,lower=True); V=np.linalg.inv(G.T@cho_solve(L,G)); return V@(G.T@cho_solve(L,Z.T@y)),V
    def sphere(s,R=200.,y=None):
        """minimum variance estimate of the mean flow of the sphere R (own form: constrained Wiener weights in the projected space)"""
        y=s.y if y is None else y; Z=s.basis(); C=Z.T@(s.FF*s.L+s.cN())@Z; q=-Z.T@(s.F[:,None]*covU(s.n,s.r,R)); G=-Z.T@(s.F[:,None]*s.n); L=cho_factor(C,lower=True); Ciq=cho_solve(L,q); CiG=cho_solve(L,G); w=Ciq+CiG@np.linalg.solve(G.T@CiG,np.eye(3)-G.T@Ciq); U=w.T@(Z.T@y); E=w.T@C@w-w.T@q-q.T@w+varU(R)*np.eye(3); s.w=Z@w; return U,E,w.T@C@w
def grid():
    """Carrick et al. 2015 in redshift space (pvhub file): radial velocity incl. external flow"""
    q=pd.read_csv(D+'pvhub/2MPP_redshift.txt',usecols=['sgx','sgy','sgz','vpred_x','vpred_y','vpred_z'],dtype=np.float32); G=np.full((129,129,129,3),np.nan,np.float32); i=np.rint((q[['sgx','sgy','sgz']].values+20000)/312.5).astype(int); G[i[:,0],i[:,1],i[:,2]]=q[['vpred_x','vpred_y','vpred_z']].values; return G
VEXT=np.array([89.,-131.,17.])     # Carrick et al. 2015, galactic cartesian
SG=SkyCoord(l=[0,90,0]*u.deg,b=[0,0,90]*u.deg,frame='galactic').supergalactic.cartesian.xyz.value   # galactic axes in supergalactic coordinates (columns)
def mapv(s,G=None):
    """radial velocity of the map (total) and its internal part, trilinear in redshift space"""
    from scipy.interpolate import RegularGridInterpolator as I
    ax=np.linspace(-20000,20000,129); G=grid() if G is None else G; ns_=s.n@SG.T; p=ns_*(c*s.zc)[:,None]; v=I((ax,)*3,G,bounds_error=False)(p); near=I((ax,)*3,G,method='nearest',bounds_error=False)(p); v=np.where(np.isfinite(v),v,near); tot=(v*ns_).sum(1); e=s.n@VEXT; bad=~np.isfinite(tot); tot=np.where(bad,e*200/np.maximum(s.r,200),tot); return tot,tot-e,int(bad.sum())
