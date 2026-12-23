"""Second program. Shares no code with the first: reads the authors' tables again, astropy for frames, matches and distances, power spectrum
of Bardeen et al. 1986, velocity covariance from 24,000 random plane waves instead of integrals, exact (not linear) velocities,
all nuisance numbers and scatters fitted by maximum likelihood inside each hypothesis."""
import numpy as np,pandas as pd,os,sys,json,warnings
from astropy.coordinates import SkyCoord; import astropy.units as u; from astropy.cosmology import FlatLambdaCDM
from scipy.optimize import minimize; from scipy.linalg import cho_factor,cho_solve
warnings.filterwarnings('ignore'); B=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/sources/'; c=299792.458; co=FlatLambdaCDM(H0=100,Om0=.315)
# ---- samples
zt=pd.read_csv(B+'ztfdr2/ztfsniadr2_lite/tables/snia_data.csv',index_col=0).set_index('ztfname'); hm=pd.read_csv(B+'ztfdr2/ztfsniadr2_lite/tables/globalhost_data.csv').set_index('ztfname')['mass']
zt=zt[(zt.sn_type=='snia-cosmo')&(zt.lccoverage_flag>0)&(zt.fitquality_flag>0)&zt.x1.between(-3,3)&zt.c.between(-.2,.3)&(zt.x1_err<1)&(zt.c_err<.1)&(zt.t0_err<1)&(zt.source=='z_gal')&(zt.mwebv<.2)]
allz=pd.read_csv(B+'ztfdr2/ztfsniadr2_lite/tables/snia_data.csv',index_col=0)
f=-2.5/np.log(10)/zt.x0; rows=[]
for i in range(len(zt)):
    r=zt.iloc[i]; g=f.iloc[i]; S=np.array([[g*g*r.x0_err**2,g*r.cov_x0_x1,g*r.cov_x0_c],[g*r.cov_x0_x1,r.x1_err**2,r.cov_x1_c],[g*r.cov_x0_c,r.cov_x1_c,r.c_err**2]]); m=hm[zt.index[i]]
    rows.append((0,r.ra,r.dec,r.redshift,-2.5*np.log10(r.x0),r.x1,r.c,0. if np.isnan(m) else np.sign(m-10)*.5,S))
hs=pd.read_csv(B+'hsf/salt_fits.dat',sep=r'\s+',comment='#'); hs=hs[hs.MWebv<.2]; hs=hs[SkyCoord(hs.RA.values*u.deg,hs.Dec.values*u.deg).match_to_catalog_sky(SkyCoord(allz.ra.values*u.deg,allz.dec.values*u.deg))[1].arcsec>5]
for r in hs.itertuples(): rows.append((1,r.RA,r.Dec,r.z_hel,r.DM,0,0,0,np.diag([r.e_DM**2,0,0])))
cs=pd.read_csv(B+'csp/B_all_noj21.csv',sep=r'\s+').merge(pd.read_csv(B+'csp/csp_sncoords.csv').drop_duplicates('sn')[['sn','snra','sndec']],on='sn'); cs=cs[(cs['sample']=='CSPII')&(cs.subtype=='Ia')&(cs.st>.5)&(cs.BV<.5)&(cs.quality>.5)&(cs.EBVmw<.2)]
for r in cs.itertuples(): rows.append((2,r.snra,r.sndec,r.zhel,r.Mmax,r.st-1,r.BV,0. if np.isnan(r.m) else r.m-10.5,np.array([[r.eMmax**2,0,r.covBV_M],[0,r.est**2,0],[r.covBV_M,0,r.eBV**2]])))
sv,ra,de,zh,m0,x1,cc,ms=[np.array([r[i] for r in rows]) for i in range(8)]; S=np.array([r[8] for r in rows]); P=SkyCoord(ra*u.deg,de*u.deg)
dip=SkyCoord(l=264.021*u.deg,b=48.253*u.deg,frame='galactic'); be=369.82/c; zc=(1+zh)*(1+be*np.cos(P.galactic.separation(dip).rad))/np.sqrt(1-be*be)-1
g=pd.read_csv(B+'cf4/snia_gal.tsv',sep='\t',comment='#').iloc[2:].apply(pd.to_numeric,errors='coerce').dropna(subset=['RAJ2000']); G=SkyCoord(g.RAJ2000.values*u.deg,g.DEJ2000.values*u.deg)
i1,i2,_,_=(*G.search_around_sky(P,2*u.arcmin)[:2],0,0); bad=np.zeros(len(P),bool); bad[i1[np.abs(zc[i1]*c-g.Vcmb.values[i2])<600]]=True
k=~bad&(zc>.015)&(zc<.0678); sv,zh,m0,x1,cc,ms,S,P,zc=sv[k],zh[k],m0[k],x1[k],cc[k],ms[k],S[k],P[k],zc[k]; n=P.galactic.cartesian.xyz.value.T; r=co.comoving_distance(zc).value; N=len(zc); print('counts',np.bincount(sv),N)
# ---- velocity covariance from random waves
kk=np.geomspace(1e-5,10,4000); Gam=.315*.6736*np.exp(-.0493*(1+np.sqrt(2*.6736)/.315)); qq=kk/Gam   # Bardeen et al. 1986 with the baryon shape of Sugiyama 1995
pk=kk**.965*(np.log(1+2.34*qq)/(2.34*qq))**2*(1+3.89*qq+(16.1*qq)**2+(5.46*qq)**3+(6.71*qq)**4)**-.5; W8=3*(np.sin(8*kk)-8*kk*np.cos(8*kk))/(8*kk)**3; pk*=.811**2/np.sum(np.gradient(kk)*kk**2*pk*W8**2/(2*np.pi**2)); print('sigma8 set, shape',round(Gam,3))
rg=np.random.default_rng(7); w=pk*np.gradient(kk); w[kk<1e-5]=0; cdf=np.cumsum(w)/w.sum(); K=24000; ks=np.interp((np.arange(K)+rg.random(K))/K,cdf,kk); v=rg.standard_normal((K,3)); v/=np.linalg.norm(v,axis=1)[:,None]
amp=np.sqrt((100*.315**.55)**2*w.sum()/(2*np.pi**2)/K); W=lambda x:3*(np.sin(x)-x*np.cos(x))/x**3
CL=np.zeros((N,N)); CU=np.zeros((N,3)); UU=np.zeros((3,3))
for a in range(0,K,3000):
    kb,vb=ks[a:a+3000],v[a:a+3000]; ph=(n*r[:,None])@(vb*kb[:,None]).T; pr=(n@vb.T)*amp; A,Bb=pr*np.cos(ph),pr*np.sin(ph); CL+=A@A.T+Bb@Bb.T; h=vb*(amp*W(kb*200))[:,None]; CU+=A@h; UU+=h.T@h
print('rms flow of the 200 sphere',np.sqrt(np.trace(UU)).round(0),'one-point radial',np.sqrt(CL.diagonal().mean()).round(0)); T=CU@np.linalg.inv(UU); CC=CL-T@UU@T.T+36**2*T@T.T
V=419*SkyCoord(l=298*u.deg,b=-8*u.deg,frame='galactic').cartesian.xyz.value; vr=n@V
def dm(vel): zz=(1+zc)/(1+vel/c)-1; return 5*np.log10(co.comoving_distance(zz).value*(1+zh))
F=-(dm(100.*np.ones(N))-dm(np.zeros(N)))/100
masks=[sv==i for i in range(3)]; ns=[7,3,7]
def unpack(p):
    out=np.zeros(N); var=np.zeros(N)
    for i,mk in enumerate(masks):
        o=[0,6,9][i]; q=p[o:o+[6,3,6][i]]; M,s=q[0],q[1]; al,b,st=(q[2],q[3],q[4]) if i!=1 else (0,0,0); si=np.exp(q[-1]); a=np.array([1,-al,-b]); out[mk]=M+s*(zc[mk]-.04)/.02+al*x1[mk]+b*cc[mk]+st*ms[mk]; var[mk]=np.einsum('i,nij,j',a,S[mk],a)+si*si
    return out,var
p0=np.array([-10.,0,-.15,2.8,-.08,-2.,0,0,-2.4,-19.,0,-.6,3.,0,-1.9])
o0=unpack(p0)[0]; e0=m0-dm(np.zeros(N))-o0
for i,j in zip((0,1,2),(0,6,9)): p0[j]+=np.median(e0[masks[i]])
def fit(mean,Cv,ss,p=p0,extra=None):
    D=dm(mean); Q=np.outer(F,F)*Cv
    def f(p):
        o,var=unpack(p[:15]); e=m0-D-o; 
        if extra is not None: e=e-dm(p[15]*vr)+dm(np.zeros(N))
        C=Q+np.diag(var+(F*ss)**2)
        try: L=cho_factor(C,lower=True)
        except Exception: return 1e9
        return .5*e@cho_solve(L,e)+np.log(np.diag(L[0])).sum()
    x=np.append(p,.5) if extra is not None else p; res=minimize(f,x,method='L-BFGS-B',options=dict(maxiter=400,maxfun=6000)); res=minimize(f,res.x,method='L-BFGS-B',options=dict(maxiter=400,maxfun=6000)); return res,f
R={}
if __name__=='__main__':
    a,fa=fit(vr,CC,200.); b,fb=fit(0*vr,CL,200.); R['lnB_ml']=b.fun-a.fun; print('lnB (claim against ordinary)',round(R['lnB_ml'],2),'scatter',np.exp(b.x[[5,8,14]]).round(3),'ZTF stretch, colour, step',b.x[2:5].round(3))
    z0,_=fit(0*vr,0*CL,300.); z1,_=fit(vr,0*CL,300.); print('fixed patterns, 300 km/s random only: printed minus zero',round(z0.fun-z1.fun,2))
    for nm,Cv,s in (('no structure',0*CL,300.),('structure around the claim',CC-36**2*T@T.T,200.)):
        x,fx=fit(0*vr,Cv,s,b.x,extra=1); gr=np.array([.8,.9,1.,1.1,1.2])*0+np.linspace(-.6,.6,5); vals=[]
        for d in gr: y=x.x.copy(); y[15]+=d; h=minimize(lambda p:fx(np.append(p,y[15])),y[:15],method='L-BFGS-B',options=dict(maxiter=200)); vals.append(h.fun)
        c2=np.polyfit(gr,vals,2)[0]; print('strength of the printed vector (1 = as printed), %s: %.2f +- %.2f'%(nm,x.x[15],1/np.sqrt(2*c2)))
    # permutation: places shuffled among supernovae of the same survey and similar redshift
    o,var=unpack(b.x); e=m0-dm(np.zeros(N))-o; w=1/(var+(F*300)**2); X=np.zeros((N,6))
    for i,mk in enumerate(masks): X[mk,2*i]=1; X[mk,2*i+1]=zc[mk]-.04
    def amp_(cv): Gm=np.column_stack([X,-F*419*cv]); return np.linalg.solve(Gm.T@(Gm*w[:,None]),Gm.T@(w*e))[-1]
    cv=vr/419; a0=amp_(cv); grp=sv*100+np.digitize(zc,[.025,.035,.045,.05,.055,.06,.064]); idx=[np.flatnonzero(grp==t) for t in np.unique(grp)]; pr=[]
    for t in range(20000):
        y=cv.copy()
        for ii in idx: y[ii]=cv[rg.permutation(ii)]
        pr.append(amp_(y))
    pr=np.array(pr); print('shuffled skies 20000: strength %.2f, shuffled mean %.2f scatter %.2f, share at least as large %.5f'%(a0,pr.mean(),pr.std(),(pr>=a0).mean()))
    # a property of a true ratio, and the chance in an ordinary universe
    CA=np.outer(F,F)*CC+np.diag(var+(F*200)**2); CB=np.outer(F,F)*CL+np.diag(var+(F*200)**2); mA=-F*vr; Xf=np.column_stack([X]+[np.where(masks[i],q_,0) for i in (0,2) for q_ in (x1,cc,ms)])
    def pr_(C): I=np.linalg.inv(C); Y=I@Xf; H=Xf.T@Y; return I-Y@np.linalg.solve(H,Y.T),-.5*np.linalg.slogdet(C)[1]-.5*np.linalg.slogdet(H)[1]
    PA,lA=pr_(CA); PB,lB=pr_(CB); lnb=lambda d:-.5*(d-mA)@PA@(d-mA)+lA+.5*d@PB@d-lB; real=lnb(e); L=np.linalg.cholesky(CB); s=np.array([lnb(L@rg.standard_normal(N)) for _ in range(5000)]); LA=np.linalg.cholesky(CA); sa=np.array([lnb(mA+LA@rg.standard_normal(N)) for _ in range(2000)])
    print('marginal lnB %.2f; 5000 ordinary skies: mean of B %.2f, share with lnB at least the real one %.4f, above 3: %.4f; 2000 skies with the claim: share at or below the real one %.3f, mean of 1/B %.2f'%(real,np.exp(s).mean(),(s>=real).mean(),(s>3).mean(),(sa<=real).mean(),np.exp(-sa).mean()))
