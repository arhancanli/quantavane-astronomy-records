import sys,io,pickle; sys.path.insert(0,'.'); sys.path.insert(0,'PATH_TO_TAP_HELPER')
from c3_lib import *; from tapr import q
class Multi(Star):
    def __init__(s,r,t,v,e,I): super().__init__(r,t,v,e); s.g=[np.array([x==i for x in I]) for i in sorted(set(I))]
    def resb(s,Y,f):
        X=s.mu+Y@s.L.T; D=s.v-np.reshape(f,(-1,1))*rv(X,s.t)
        for k in s.g: D[:,k]-=((D[:,k]@s.w[k])/s.w[k].sum())[:,None]
        pen=np.stack([np.maximum(0,X[:,3]-.985)*200,np.maximum(0,-X[:,3])*200,np.maximum(0,.1*s.mu[1]-X[:,1])/s.mu[1]*50],1); return np.hstack([D/s.e,Y,pen])
    def c0(s): return (s.resb(np.zeros((1,s.d)),0.)[0]**2).sum()
vis,el,R,T=load()
# BD+29 2346
s0='1464103812327049984'; t=T[('A',s0)]; v,jd,e,V=good(vis,t['ap']); so=[l.split('\t') for l in open('../check2/soph.tsv') if l.strip() and l.split('\t')[0].strip().isdigit()]; so=[(2400000.5+F(a[3]),F(a[4]),F(a[5]),a[2].strip()) for a in so]
S=np.array([x[:2] for x in so if x[3]=='S']); E=[x for x in so if x[3]=='E']; early=S[:,0]<2455900; ps=[(S[h,0].mean(),S[h,1].mean()) for h in(early,~early)]; print('SOPHIE epochs',[(round(a-2400000),round(b,3)) for a,b in ps],'n',len(S),'span first',np.ptp(S[early,0]),'ELODIE',E)
def run(lab,pts):
    tt=np.r_[jd,[p[0] for p in pts]]; vv=np.r_[V,[p[1] for p in pts]]; ee=np.r_[e,[p[2] for p in pts]]; I=['A']*len(jd)+[p[3] for p in pts]; z=Multi(el[(s0,t['st'])],tt,vv,ee,I); rng=np.random.default_rng(2); r=[]
    for sg in(1,-1):
        st,_=z.starts(sg,rng,8000,3); c,y=z.fixed(sg,st); r.append((c,sg,z.free(sg,[(y,1.),(y,.5)]),z.fixed(sg*.55,[y,st[1]])[0]))
    r.sort(key=lambda a:a[0]); print(f"  {lab:34s} f {r[0][2][1]:.2f}+-{r[0][2][2]:.2f} chi2 dark {r[0][0]:.1f} twin(.55) {r[0][3]:.1f} still {z.c0():.1f} n {len(tt)}")
run('APOGEE',[]); so2=[(a,b,.05,'S') for a,b in ps]; run('+SOPHIE',so2); run('+SOPHIE+ELODIE one shift',so2+[(x[0],x[1],.08,'S') for x in E]); run('ELODIE zero point +-0.15',so2+[(x[0],x[1],.17,'S') for x in E]); run('ELODIE zero point +-0.30',so2+[(x[0],x[1],.31,'S') for x in E])
# five orbits called false
five={'834923367257321856':'HD 91347','31251045334952960':'HD 19518','1935133906477014016':'HD 218868','4879850208590379904':'HIP 22907','4258375617747092864':'HIP 92200'}
X={o['sid']:o for o in json.load(open(D+'xapC.json'))}; ST=pickle.load(open(D+'stations.pkl','rb'))   # written by this lane
eC={}
for g in('main','supp'):
    for r in csv.DictReader(open(D+f'elC_{g}.csv')):
        if r['source_id'] in five and names(r) and r['correlations']: eC.setdefault(r['source_id'],[]).append(r)
M={}
for r in csv.DictReader(open(D+'elC_mass.csv')): M.setdefault(r['source_id'],r['m1'])
g=q(f"select source_id,ra,dec,phot_g_mean_mag as g,bp_rp,parallax,pmra,pmdec from gaiadr4.gaia_source where source_id in ({','.join(five)})",20,3,90); G={r['source_id']:r for r in csv.DictReader(io.StringIO(g))}
soub={}
for s,n in five.items():
    r=max(eC[s],key=lambda r:F(r['significance'])); mu,L=prior(r); X0=mu+np.random.default_rng(1).normal(size=(5000,L.shape[1]))@L.T; X0=X0[(X0[:,0]>0)&(X0[:,1]>0)&(X0[:,3]<.95)&(X0[:,3]>=0)&(X0[:,5]>.02)]; K=2*np.pi*149597870.7/86400*X0[:,0]/X0[:,1]*np.abs(np.sin(X0[:,2]))/(X0[:,5]*np.sqrt(1-X0[:,3]**2)); y=(X0[:,0]/X0[:,1])**3/(X0[:,5]/365.25)**2; m1=F(M.get(s)); m=np.full(len(y),.05)
    for _ in range(80): m=(y*(m1+m)**2)**(1/3)
    d=[]
    for k,a in enumerate(X[s]['m']):
        for st in ST:
            if st[0]==a[0] and st[1]==a[1]:
                x=np.array([F(u) for w in st[4] for u in w[:3]]).reshape(-1,3); x=x[np.isfinite(x).all(1)]
                for lab,h in (('pre',x[:,0]<2457175),('post',x[:,0]>=2457175)) if a[0]!='HIR' else (('',x[:,0]>0),):
                    if h.sum()>2: d.append(f"{a[0]} {a[1]} {lab} n{h.sum()} rms {np.std(x[h,1]):.1f} m/s span {np.ptp(x[h,0]):.0f} d")
    print(n,'G %.2f plx %.1f'%(F(G[s]['g']),F(G[s]['parallax'])),'P %.2f+-%s'%(mu[5],r['period_error'][:6]),'sig',r['significance'][:4],'dark mass %.0f (%.0f-%.0f)'%tuple(np.percentile(m*1047.57,[50,2.5,97.5])),'K expected %.2f km/s, 2.5 pct %.2f, 0.1 pct %.2f'%tuple(np.percentile(K,[50,2.5,.1])),'|',d)
for s,n in five.items():
    r=q(f"select source_id,phot_g_mean_mag as g,parallax,distance(point({G[s]['ra']},{G[s]['dec']}),point(ra,dec))*3600 as d from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({G[s]['ra']},{G[s]['dec']},0.0167)) and phot_g_mean_mag<13 order by d",20,3,90); print(n,'stars G<13 in 60 arcsec:',[(x['g'][:5],x['parallax'][:5],x['d'][:5]) for x in csv.DictReader(io.StringIO(r))])
print('RESULT old')
