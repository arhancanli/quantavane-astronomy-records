# own f and mass for six stars of set B plus the two confirmed ones, from the raw VizieR visits; own star masses for red dwarfs (Mann 2019, 2MASS Ks through the Gaia archive)
import sys,gzip,io; sys.path.insert(0,'.'); sys.path.insert(0,'PATH_TO_TAP_HELPER')
from c3_lib import *; from tapr import q
from scipy.stats import multivariate_t as MT
main={r['name']:r for r in csv.DictReader(open('../release/tables/main_table.csv'))}; N=['LP 387-32','G 100-32','LSPM J0553+1742','LP 415-162','UCAC4 734-102082','TYC 8548-130-1','KOI-7151','BD+29 2346','TYC 3065-418-1']
ap={main[n]['apogee']:n for n in N}; raw=collections.defaultdict(list)
if os.path.exists('raw9.json'): raw=json.load(open('raw9.json'))
else:
    for l in gzip.open('../data/rv/ap_vis.tsv.gz','rt'):
        k=l[:18].strip()
        if k in ap: raw[ap[k]].append([x.strip() for x in l.rstrip('\n').split('\t')])
    json.dump(raw,open('raw9.json','w'))
_,el,_,T=load(); ids=','.join(main[n]['gaia'] for n in N)
r=q(f"select b.source_id,g.parallax,g.phot_g_mean_mag as g,g.bp_rp,t.ks_m,t.j_m from gaiadr3.gaia_source as g join gaiadr3.tmass_psc_xsc_best_neighbour as b on b.source_id=g.source_id join gaiadr1.tmass_original_valid as t on t.designation=b.original_ext_source_id where g.source_id in ({ids})",50,3,90)
KS={x['source_id']:x for x in csv.DictReader(io.StringIO(r))} if r[:3]!='ERR' else {}; print('2MASS rows',len(KS),r[:60] if not KS else '')
MA=[-0.642,-0.208,-8.43e-4,7.87e-3,1.42e-4,-2.13e-4]
def mann(mk): x=mk-7.5; return 10**sum(a*x**i for i,a in enumerate(MA))
def dark(X,M1):
    y=(X[:,0]/X[:,1])**3/(X[:,5]/365.25)**2; m=np.full(len(X),.05)
    for _ in range(120): m=(y*(M1+m)**2)**(1/3)
    return m*1047.57
def samp(s,sg,free,rng,n=30000,y0=None):
    st,_=s.starts(sg,rng); c,y=s.fixed(sg,st)
    if free: cf,f0,sf,yf=s.free(sg,[(y,1.),(np.zeros(s.d),1.),(y,.4)]); mu=np.r_[yf,f0]; J=s.jac(yf,f0,1,sg)
    else: mu=y; J=s.jac(y,sg)
    C=np.linalg.pinv(J.T@J)
    for it in range(4):
        Z=np.atleast_2d(MT(mu,C*1.2+1e-12*np.eye(len(mu)),df=5,allow_singular=True,seed=rng).rvs(n)); Y=Z[:,:s.d]; f=sg*Z[:,-1] if free else np.full(n,sg); lp=-.5*(s.resb(Y,f)**2).sum(1)
        if free: lp=np.where(Z[:,-1]>0,lp,-1e99)
        lq=MT(mu,C*1.2+1e-12*np.eye(len(mu)),df=5,allow_singular=True).logpdf(Z); w=np.exp(lp-lq-(lp-lq).max()); w/=w.sum(); mu=w@Z; C=((Z-mu)*w[:,None]).T@(Z-mu)
    return Z,w,1/(w**2).sum(),np.exp((lp-lq).max())*0+ (lp-lq).max()+np.log(np.mean(np.exp(lp-lq-(lp-lq).max())))
def wq(x,w,p): i=np.argsort(x); return np.interp(p,np.cumsum(w[i]),x[i])
for n in N:
    m=main[n]; b=T[(m['set'],m['gaia'])]; v=[a for a in raw[n] if 0<F(a[3])<2 and F(a[1])>2455000 and np.isfinite(F(a[2]))]; jd=np.array([F(a[1]) for a in v]); V=np.array([F(a[2]) for a in v]); e=sigA([F(a[3]) for a in v]); s=Star(el[(m['gaia'],b['st'])],jd,V,e); rng=np.random.default_rng(11)
    sg=min((1,-1),key=lambda z:s.fixed(z,s.starts(z,rng)[0])[0]); Z,w,es,lz=samp(s,sg,0,rng); X=s.mu+Z@s.L.T; Zf,wf,ef,_=samp(s,sg,1,rng); f=wf@Zf[:,-1]; sf=math.sqrt(wf@(Zf[:,-1]-f)**2)
    k=KS.get(m['gaia']); Mg=b['M1']; mk=F(k['ks_m'])+5*math.log10(s.mu[1]/100) if k else math.nan; Mk=mann(mk) if mk>4.5 else math.nan; M0=Mk if Mk==Mk and Mk<.7 else Mg; q_=wq(dark(X,np.maximum(rng.normal(M0,.1*M0,len(X)),.05)),w,[.023,.5,.977]); a=w@(X[:,0]/X[:,1]); mdl=rv(np.array([w@X]),jd)[0]*sg; mdl-=((mdl-V)@s.w)/s.w.sum()
    c1,_=s.fixed(sg,s.starts(sg,rng)[0]); c0=((V-(V@s.w)/s.w.sum())**2)@s.w
    print(f"{n:17s} n{len(V)} rows raw {len(raw[n])} ep{epochs(jd)} f {f:.2f}+-{sf:.2f} (paper {F(m['f']):.2f}+-{F(m['sf']):.2f}) mass {q_[1]:.0f} ({q_[0]:.0f}-{q_[2]:.0f}) paper {F(m['m']):.0f} ({F(m['mlo']):.0f}-{F(m['mhi']):.0f}) | MKs {mk:.2f} Mann {Mk:.3f} Gaia {Mg:.2f} paper {F(m['M1']):.2f} a_star {a:.3f} au | chi2 dark {c1:.1f} still {c0:.1f} | ess {es:.0f}/{ef:.0f} range of prediction {np.ptp(mdl):.2f} measured {np.ptp(V):.2f} med err {np.median(e):.2f}")
    if n in('KOI-7151',):
        # each epoch left out
        g=np.cumsum(np.r_[1,np.diff(np.sort(jd))>15]); o=np.argsort(jd); fs=[]
        for z in range(1,g.max()+1):
            h=np.sort(o[g!=z]); s2=Star(el[(m['gaia'],b['st'])],jd[h],V[h],e[h]); st,_=s2.starts(sg,rng,8000,3); y=s2.fixed(sg,st)[1]; cc=s2.free(sg,[(y,1.)]); fs.append('%.2f+-%.2f'%(cc[1],cc[2]))
        print('   one epoch left out:',' '.join(fs)); print('   epochs: jd mean data err model:',' | '.join('%d %.2f %.2f %.2f'%(jd[o[g==z]].mean()-2450000,np.average(V[o[g==z]],weights=1/e[o[g==z]]**2),(1/e[o[g==z]]**2).sum()**-.5,mdl[o[g==z]].mean()) for z in range(1,g.max()+1)))
print('RESULT six')
