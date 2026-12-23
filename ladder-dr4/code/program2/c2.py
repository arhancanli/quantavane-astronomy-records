# (c) Milky Way step. usage: c2.py   (DR4 values stay hidden until data/OPENED exists)
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lib2 import *
from astropy.io import fits
def tab21():
    p=open(D+'r21_arxiv2012.08534.txt').read().split('[[p'); L=[]
    for k in (5,6,7):
        for l in p[k].split('\n'):
            m=re.match(r'^(V-\d+-[A-Z]{3}|[A-Z0-9]{1,5}-[A-Z]{3})(e?)(∗*)\s+(.*)',l)
            if not m: continue
            v=[F(x) if re.match(r'^-?[\d.]+$',x) and x!='.' else np.nan for x in m[4].split()]
            L.append(dict(name=nm(re.sub(r'^V-(\d)',r'V\1',m[1])),bad=m[3],logP=v[0],mW=v[7],s=v[8],fe=v[9],pi=v[12] if len(v)>13 else np.nan,spi=v[13] if len(v)>13 else np.nan))
    return L
T21=tab21(); c7={nm(r['Cepheid']):r['GaiaDR3'] for r in tsv('cra_table7.tsv')}; ids={r['name']:r['id4'] for r in csv.DictReader(open(D+'cc_ids.csv'))}
S4={}; S3={}
R3={r['source_id']:r for r in rows('cep3_0.csv')}; C4={r['source_id']:r for r in rows('cc4.csv')}; R4={}; C3={}
for r in rows('cep4_0.csv'):   # several DR4 neighbours per DR3 star: keep the one of equal brightness
    k=r['dr3_source_id']; u=lambda q: abs(F(q['gmag'])-F(R3[k]['gmag'])) if k in R3 else F(q['angular_distance'])
    if k not in R4 or u(r)<u(R4[k]): R4[k]=r
for r in rows('cc3.csv'):
    k=r['id4']; u=lambda q: abs(F(q['gmag'])-F(C4[k]['gmag']))
    if k not in C3 or u(r)<u(C3[k]): C3[k]=r
for t in T21:
    n=t['name']
    if n in c7 and c7[n] in R4: S4[n]=R4[c7[n]]; S3[n]=R3.get(c7[n])
    elif n in ids: S4[n]=C4.get(ids[n]); S3[n]=C3.get(ids[n])
def fit(N,dr,b,ZW,dp=0.,ds=1.,sint=.06,infl=1.,blind=None,M0=None,sM0=None,cov=True,mode='iter'):
    t=[x for x in T21 if x['name'] in N]; S=[(S4 if dr==4 else S3)[x['name']] for x in t]; lp,mW,s,fe=(np.array([x[k] for x in t]) for k in('logP','mW','s','fe'))
    p=corr4(S) if dr==4 else corr3(S); e=1.1*infl*col(S,'parallax_error'); a,d=col(S,'ra'),col(S,'dec'); n=len(t); Cs=pairV(a,d,a,d,dr)
    if dr==4: Cs=Cs+calcZ(col(S,'gmag'),cc4(S),a,d,nargout=3)[2]
    if not cov: Cs=Cs*0
    mu=lambda M: mW-M-b*(lp-1)-ZW*fe; best=None
    st={'f0':None}
    def chi(M):
        f=10**(-.2*(mu(M)-10)); f0=f if st['f0'] is None else st['f0']; C=Cs+np.diag(e**2+(.4605*f0)**2*(s**2+sint**2)); I=np.linalg.inv(C); ld=np.linalg.slogdet(C)[1] if mode=='ml' else 0.; r=p-f; A=I.sum()+ds**-2; B=I.sum(0)@r+dp/ds**2; dl=B/A; q=r-dl
        return ld+q@I@q+((dl-dp)/ds)**2+(((M-M0)/sM0)**2 if M0 else 0),dl,A**-.5,q/np.sqrt(np.diag(C))
    M=-5.9; g=np.arange(-6.25,-5.6,.005)
    for it in range(4 if mode=='iter' else 1):
        if mode=='iter': st['f0']=10**(-.2*(mu(M)-10))
        x=np.array([chi(m)[0] for m in g]); i=x.argmin(); c=np.polyfit(g[max(0,i-6):i+7],x[max(0,i-6):i+7],2); M=-c[1]/2/c[0]; sM=c[0]**-.5
    x0,dl,sd,z=chi(M); D2=[chi(M+u)[1] for u in(-sM,sM)]; sd=math.hypot(sd,(D2[1]-D2[0])/2)
    return dict(M=M,sM=sM,d=dl*1000,sd=sd*1000,chi2=x0,n=n,z=z,names=[q['name'] for q in t],S=S)
_c=None
def H0(M=None,sM=None,only=None,drop=(),shoes=False):
    global _c
    B=W+'/program1/'
    if _c is None:
        L=fits.getdata(B+'alll_shoes_ceph_topantheonwt6.0_112221.fits').astype(float); y=fits.getdata(B+'ally_shoes_ceph_topantheonwt6.0_112221.fits').astype(float).ravel(); C=fits.getdata(B+'allc.fits').astype(float)
        if L.shape[0]!=len(y): L=L.T
        one=[i for i in range(len(y)) if (L[i]!=0).sum()==1 and np.count_nonzero(C[i])==1]; _c=(L,y,C,one)
    L,y,C,one=_c; y=y.copy(); C=C.copy() if (M is not None or drop or only) else C
    G=[i for i in one if abs(y[i]+5.9034)<.002]; HS=[i for i in one if abs(y[i]+5.804)<.002]; assert len(G)==1 and len(HS)==1,(G,HS)
    if M is not None: y[G[0]]=M; C[G[0],G[0]]=sM**2
    for i in drop: C[i,i]=1e2
    from scipy.linalg import cho_factor,cho_solve
    f=cho_factor(C,lower=True,overwrite_a=C is not _c[2]); X=cho_solve(f,np.c_[L,y]); A=L.T@X[:,:-1]; r=np.linalg.solve(A,L.T@X[:,-1]); K=np.linalg.inv(A); im=int(np.nonzero(L[G[0]])[0][0]); q=r[-1]; h=10**(q/5)
    return h,h*math.log(10)/5*math.sqrt(K[-1,-1]),r[im],math.sqrt(K[im,im]),G,HS,one
if __name__=='__main__':
    old={nm(r['name']):r for r in csv.DictReader(open(W+'/program1/ceph_r21.csv'))}; print('2021 table: rows read',len(T21),'flagged',sum(bool(t['bad']) for t in T21),'; rows that differ from the first program\'s copy:',[t['name'] for t in T21 if t['name'] not in old or abs(F(old[t['name']]['mW'])-t['mW'])>1e-6 or abs(F(old[t['name']]['FeH'])-t['fe'])>1e-6][:5],'| only there:',[n for n in old if n not in {t['name'] for t in T21}])
    N=[t['name'] for t in T21 if not t['bad'] and np.isfinite(t['pi']) and S3.get(t['name']) and S4.get(t['name'])]; print('used',len(N),'no identification:',[t['name'] for t in T21 if not t['bad'] and t['name'] not in N])
    t={x['name']:x for x in T21}; x=1000*(corr3([S3[n] for n in N])-np.array([t[n]['pi'] for n in N])); print(f'my DR3 corrected parallaxes - table: mean {x.mean():+.2f} worst {np.abs(x).max():.1f} uas')
    tr=[(n,F(r['parallax'])*1000,F(r['gparallax'])*1000,r['astrometry_origin'],r['astro_pipeline']) for n,r in S4.items() if r and r['astrometry_origin']!='all_source_astrometry']; print('of',sum(1 for r in S4.values() if r),'HST Cepheids gaia_source does not hold the ordinary solution for',len(tr),'(no parallax for',sum(not np.isfinite(q[2]) for q in tr),'); astro_pipeline of all:',{r['astro_pipeline'] for r in S4.values() if r})
    for q in tr[:4]: print('  ',q[0],f'ordinary {q[1]:.0f} gaia_source {q[2]:.0f}',q[3])
    r=fit(N,3,-3.26,-.17,ds=.01,cov=False); print(f"CONTROL DR3 as in 2021 (independent errors, prior 0 +- 10): M {r['M']:.3f} +- {r['sM']:.3f} shift {r['d']:+.1f} +- {r['sd']:.1f} chi2 {r['chi2']:.1f}; published -5.915 +- 0.022, 14 +- 6, 68.2")
    for md in('ml','chi'): r=fit(N,3,-3.26,-.17,cov=False,mode=md); print(f"   same, weights '{md}': M {r['M']:.3f} shift {r['d']:+.1f}")
    r=fit(N,3,-3.26,-.17); print(f"DR3, 2021 slopes: M {r['M']:.3f} +- {r['sM']:.3f} shift {r['d']:+.1f} +- {r['sd']:.1f} chi2 {r['chi2']:.1f}/{r['n']-2}")
    r3=fit(N,3,-3.299,-.217); print(f"DR3, 2022 slopes: M {r3['M']:.3f} +- {r3['sM']:.3f} shift {r3['d']:+.1f} +- {r3['sd']:.1f}")
    h=H0(); print(f'matrices as published H0 {h[0]:.3f} +- {h[1]:.3f} M {h[2]:.4f}; gaia row',h[4],'HST row',h[5]); L,y,C,one=_c
    print('single-parameter rows (row, parameter, y, sigma):',[(i,int(np.nonzero(L[i])[0][0]),round(y[i],4),round(C[i,i]**.5,4)) for i in one][:14])
