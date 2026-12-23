"""First program. Modes: noise (scatter only, no flow printed), mock (artificial skies), real (the numbers)."""
import os,sys,json; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from first_lib import *
E0=unit(298,-8); VP=vec(W200); SS=200.; SD=300.
ALL=pd.read_csv(HERE+'/work/later.csv',dtype={'name':str,'alt':str})
def pick(surveys=('ZTF','HSF','CSP2'),z0=.015,z1=.0678,ebv=.2,src=('z_gal',),dedup=True,sel=None):
    t=ALL[ALL.good&~ALL.inCF4&(ALL.zcmb>z0)&(ALL.zcmb<z1)&(ALL.ebv<ebv)&ALL.survey.isin(surveys)&~(ALL.survey.eq('ZTF')&~ALL.src.isin(src))]
    if dedup and 'ZTF' in surveys: t=t[~t.inZTF.astype(bool)]
    if sel is not None: t=t[sel(t)]
    return t.reset_index(drop=True)
def design(t,slope_term=True):
    X=[]; nm=[]
    for s in t.survey.unique():
        m=(t.survey==s).values.astype(float); add=lambda v,k: (X.append(m*np.nan_to_num(np.asarray(v,float))),nm.append(s+k)); add(np.ones(len(t)),'_M')
        if slope_term: add((t.zcmb-.04)/.02,'_slope')
        if s=='ZTF': add(t.x1,'_x1'); add(t.c,'_c'); add(np.where(t.mass.isna(),0,np.where(t.mass>10,.5,-.5)),'_step')
        if s=='CSP2': add(t.x1,'_s'); add(t.x1**2,'_s2'); add(t.c,'_c'); add(np.where(t.mass.isna(),0,t.mass-10.5),'_mass')
    return np.array(X).T,nm
def vmeas(t,co):
    v=t.v_mB.values.copy()+(K5*t.ez.fillna(0).values/t.zcmb.values)**2
    for s,a,c in (('ZTF','ZTF_x1','ZTF_c'),('CSP2','CSP2_s','CSP2_c')):
        m=(t.survey==s).values; A=co.get(a,0); B=co.get(c,0); q=t[m]
        v[m]+=A*A*q.v_x1+B*B*q.v_c-2*A*q.c_mx-2*B*q.c_mc+2*A*B*q.c_xc
    return np.maximum(v,1e-5)
def geom(t): n=unit(t.l.values,t.b.values); z=t.zcmb.values; return n,z,Dc(z),slope(z)
def noise(t,slope_term=True,verbose=False):
    """scatter of each survey from a fit with a free flow (hypothesis-neutral); the flow itself is not returned or printed"""
    from scipy.optimize import minimize_scalar
    n,z,r,F=geom(t); X,nm=design(t,slope_term); d=t.mB.values-mu(z,t.zhel.values); co={'ZTF_x1':-.15,'ZTF_c':3.,'CSP2_s':-1.,'CSP2_c':2.7}; out=np.zeros(len(t)); info={}
    for s in t.survey.unique():
        m=(t.survey==s).values; k=[i for i,q in enumerate(nm) if q.startswith(s+'_')]; G=np.hstack([X[m][:,k],-F[m][:,None]*n[m]])
        for _ in range(4):
            v=vmeas(t,co)[m]+(F[m]*SD)**2
            def f(si,full=False):
                w=1/(v+si*si); V=np.linalg.inv(G.T@(G*w[:,None])); b=V@(G.T@(w*d[m])); e=d[m]-G@b
                return (b,e,w) if full else .5*(w*e*e).sum()-.5*np.log(w).sum()-.5*np.linalg.slogdet(V)[1]
            si=minimize_scalar(f,bounds=(0,.4),method='bounded').x; b,e,w=f(si,True); co.update({nm[i]:b[j] for j,i in enumerate(k)})
        out[m]=vmeas(t,co)[m]+si*si; info[s]=dict(n=int(m.sum()),sigma_int=round(float(si),3),rms=round(float(e.std()),3),**{nm[i]:round(float(b[j]),3) for j,i in enumerate(k) if '_M' not in nm[i]})
    if verbose: print(json.dumps(info,indent=0).replace('\n',' '))
    return out,d
class Test:
    def __init__(s,t,out,slope_term=True,W=W200,R=200.,ss=SS,sd=SD,extra=None):
        n,z,r,F=geom(t); X,_=design(t,slope_term); X=X if extra is None else np.hstack([X,extra]); s.X,s.F,s.n,s.r=X,F,n,r; V=vec(W); s.V=V; s.e0=V/W[0]; FF=F[:,None]*F[None]
        CL_=Cvv(n,r); T=CvU(n,r,R)/CUU(R); Cc=CL_-CUU(R)*T@T.T+W[3]**2*T@T.T; N=np.diag(out+(F*ss)**2)
        s.mA=-F*(n@V); s.CA=FF*Cc+N; s.CB=FF*CL_+N; s.PA,s.lA=s._p(s.CA); s.PB,s.lB=s._p(s.CB); s.nd=1/(out+(F*sd)**2)
        G=np.hstack([X,s.mA[:,None]]); s.Va=np.linalg.inv(G.T@(G*s.nd[:,None])); s.wa=(s.Va@(G*s.nd[:,None]).T)[-1]; s.sa=np.sqrt(s.Va[-1,-1])
        G3=np.hstack([X,-F[:,None]*n]); s.V3=np.linalg.inv(G3.T@(G3*s.nd[:,None])); s.w3=(s.V3@(G3*s.nd[:,None]).T)[-3:]
        _,s.err,s.sc,s.w=mv(np.zeros(len(t)),X,F,n,r,N,R); s.se=np.sqrt(s.e0@s.err@s.e0); s.so=np.sqrt(s.e0@s.sc@s.e0); s.W=W
    def _p(s,C): Ci=np.linalg.inv(C); Y=Ci@s.X; M=s.X.T@Y; return Ci-Y@np.linalg.solve(M,Y.T),-.5*np.linalg.slogdet(C)[1]-.5*np.linalg.slogdet(M)[1]
    def __call__(s,d):
        e=d-s.mA; lnB=(-.5*e@s.PA@e+s.lA)-(-.5*d@s.PB@d+s.lB); U=s.w.T@d; par=U@s.e0; lim=2*np.hypot(s.se,s.W[3])
        v='holds' if lnB>3 and abs(par-s.W[0])<lim else 'falls' if lnB<-3 and s.W[0]-par>lim else 'cannot tell'
        return dict(lnB=lnB,par=par,a=s.wa@d,U=U,U3=s.w3@d,verdict=v)
    def diag(s,d,means):
        P=np.diag(s.nd)-(s.X*s.nd[:,None])@np.linalg.solve(s.X.T@(s.X*s.nd[:,None]),(s.X*s.nd[:,None]).T); return {k:float(-.5*(d-m)@P@(d-m)) for k,m in means.items()}
def themap(t):
    """radial velocity from the galaxy map 2M++ (Carrick et al. 2015, redshift-space grid of pvhub), external flow included"""
    p=unit(47.37,6.32); x=unit(137.37,0.); y=np.cross(p,x); n,z,r,F=geom(t); c=np.stack([n@x,n@y,n@p],1)*z[:,None]*CL
    fn=HERE+'/work/vproj.npy'
    if not os.path.exists(fn):
        q=pd.read_csv(D+'/pvhub/2MPP_redshift.txt',usecols=['sgx','sgy','sgz','vproj_2MPP'],dtype=np.float32); i=np.round((q[['sgx','sgy','sgz']].values+20000)/312.5).astype(int); g=np.full((129,)*3,np.nan,np.float32); g[i[:,0],i[:,1],i[:,2]]=q.vproj_2MPP.values; np.save(fn,g)
    g=np.load(fn); i=np.round((c+20000)/312.5).astype(int); ok=((i>=0)&(i<129)).all(1); v=np.full(len(t),np.nan); v[ok]=g[tuple(i[ok].T)]
    o=pd.read_csv(D+'/pvhub/2MPP_redshift_out.txt',sep=r'\s+'); bad=np.isnan(v); vo=np.stack([np.interp(z,o.z,o[k]) for k in ('Vsgx','Vsgy','Vsgz')],1); v[bad]=((c/np.linalg.norm(c,axis=1)[:,None])*vo).sum(1)[bad]; return v,bad.sum()
def mock(t,out,nsim=500,seed=1,tag='main',W=W200,R=200.):
    T=Test(t,out,W=W,R=R); g=np.random.default_rng(seed); LA,LB=np.linalg.cholesky(T.CA),np.linalg.cholesky(T.CB); res={}
    for k,(m,L) in dict(with_flow=(T.mA,LA),ordinary=(0*T.mA,LB),half_flow=(T.mA/2,LA)).items():
        q=[T(m+L@g.standard_normal(len(t))) for _ in range(nsim)]; b=np.array([i['lnB'] for i in q]); p=np.array([i['par'] for i in q]); v=[i['verdict'] for i in q]
        print('%s %-9s n %d sky %d: lnB median %.1f (16-84: %.1f %.1f) | speed along printed %.0f +- %.0f | holds %.3f falls %.3f cannot tell %.3f'%(tag,k,len(t),nsim,np.median(b),*np.percentile(b,[16,84]),p.mean(),p.std(),*[v.count(i)/nsim for i in ('holds','falls','cannot tell')]))
    vm,bad=themap(t); u=T.w.T@(-T.F*vm); print('%s error of the speed along printed: %.0f (noise and window), scatter in an ordinary universe %.0f, simple amplitude error %.2f; map predicts %.0f along printed for the same places (%d places outside the grid)'%(tag,T.se,T.so,T.sa,u@T.e0,bad))
    return T
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='noise':
        t=pick(); noise(t,verbose=True); t=pick(('HSFebv',),dedup=False); noise(t,verbose=True)
    if mode=='mock':
        t=pick(); out,_=noise(t); mock(t,out); 
        for s in (('ZTF',),('HSF',),('CSP2',)):
            q=pick(s,dedup=False); o,_=noise(q); mock(q,o,200,2,s[0])
        q=pick(z1=.0506); o,_=noise(q); mock(q,o,200,3,'R150',W150,150.)

    if mode=='real':
        out_={}
        def one(tag,t,slope_term=True,W=W200,R=200.,ss=SS,sd=SD,cal=False,maps=False):
            o,d=noise(t,slope_term); n=unit(t.l.values,t.b.values); T=Test(t,o,slope_term,W,R,ss,sd,(n@unit(W[1],W[2]))[:,None] if cal else None); q=T(d); U=q['U']; a=np.linalg.norm(U)
            r=dict(n=len(t),lnB=round(float(q['lnB']),2),along=round(float(q['par']),0),err=round(float(T.se),0),ordinary_scatter=round(float(T.so),0),simple_ratio=round(float(q['a']),2),simple_err=round(float(T.sa),2),U=[round(float(x)) for x in U],U_err=[round(float(x)) for x in np.sqrt(np.diag(T.err))],size=round(float(a)),l=round(float(np.degrees(np.arctan2(U[1],U[0]))%360)),b=round(float(np.degrees(np.arcsin(U[2]/a)))),U_simple=[round(float(x)) for x in q['U3']],U_simple_err=[round(float(x)) for x in np.sqrt(np.diag(T.V3[-3:,-3:]))],verdict=q['verdict'])
            if maps: vm,_=themap(t); r['lnL_fixed_patterns']={k:round(v,2) for k,v in T.diag(d,dict(zero=0*d,printed=T.mA,map=-T.F*vm)).items()}; r['map_along']=round(float(T.w.T@(-T.F*vm)@T.e0))
            out_[tag]=r; print(tag,json.dumps(r)); return T,q
        A=pick(); one('MAIN',A,maps=True); one('R150',pick(z1=.0506),W=W150,R=150.,maps=True)
        for s in ('ZTF','HSF','CSP2','HSFebv'): one('only '+s,pick((s,),dedup=False),maps=True)
        one('without ZTF',pick(('HSF','CSP2'),dedup=False)); one('without HSF',pick(('ZTF','CSP2'))); one('without CSP2',pick(('ZTF','HSF')))
        one('V1 z<0.06',pick(z1=.06)); one('V2 z>0.023',pick(z0=.023)); one('V3 no slope',A,False); one('V4 all redshift sources',pick(src=('z_gal','z_snid','z_nonSEDm','z_SEDm')))
        one('V6 no dust cut',pick(ebv=9)); one('V6b dust below 0.05',pick(ebv=.05)); one('V7 constant magnitude dipole free',A,cal=True); one('V11 small scatter 100',A,ss=100.,sd=150.); one('V11 large scatter 350',A,ss=350.,sd=450.)
        for a,b in ((.015,.035),(.035,.05),(.05,.0678),(.0678,.1)): one('shell %g-%g'%(a,b),pick(z0=a,z1=b),b>.05)
        one('sky ahead of the printed direction',pick(sel=lambda t:unit(t.l.values,t.b.values)@E0>0)); one('sky behind',pick(sel=lambda t:unit(t.l.values,t.b.values)@E0<=0))
        one('galactic north',pick(sel=lambda t:t.b>0)); one('galactic south',pick(sel=lambda t:t.b<=0)); one('declination above 0',pick(sel=lambda t:t.dec>0)); one('declination below 0',pick(sel=lambda t:t.dec<=0))
        one('ZTF before 1 Nov 2019',pick(('ZTF',),sel=lambda t:t.mjd<58788)); one('ZTF after 1 Nov 2019',pick(('ZTF',),sel=lambda t:t.mjd>=58788))
        json.dump(out_,open(HERE+'/data/results_first.json','w'),indent=1); print('ITEMS',len(out_))
