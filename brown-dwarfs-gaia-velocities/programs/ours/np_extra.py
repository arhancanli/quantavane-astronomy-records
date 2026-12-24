# step five: numbers asked for by the second reader, computed again with our own programs -> release/tables/extra_checks.json
import sys,os; H='./'; os.chdir(H); sys.path.insert(0,'code'); sys.argv=['x','none']; from np_full import *
import io; sys.path.insert(0,'PATH_TO_TAP_HELPER'); from tapr import q
out={}; Q="select count(distinct source_id) as n from gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 where gaia_candidate_id like 'Gaia-BDASOI%'"; r=q(Q,10,5,110); print(r[:200]); out['gaia_brown_dwarf_list']=dict(query=Q,answer=int(r.split()[1]) if r[:3]!='ERR' else None,asked='24 Dec 2026')
S=json.load(open('data/full_samp.json')); s='2107203009456314496'; v,A=prior(el[(s,B[s]['st'])]); rng=np.random.default_rng(11); X=v+rng.normal(size=(60000,len(A)))@A; X=X[good(X,v)]
for lab,M in(('orbit_alone_star_from_Ks',S[s]['M1']),('orbit_alone_star_from_Gaia',S[s]['M1gaia'])): m=np.percentile(m2dark(X[:,0]/X[:,1],X[:,5],np.maximum(rng.normal(M,.1*M,len(X)),.05)),[2.3,50,97.7]); out.setdefault('KOI-7151',{})[lab]=dict(star=M,low=m[0],mid=m[1],high=m[2]); print('KOI-7151',lab,'%.2f'%M,np.round(m,1))
# J12272628+2446569: the 3.94-day velocity orbit of Gaia DR3 against the APOGEE visits
s='3960124193836508288'; r=q(f"select nss_solution_type,period,t_periastron,eccentricity,arg_periastron,semi_amplitude_primary,semi_amplitude_primary_error,period_error from gaiadr3.nss_two_body_orbit where source_id={s}",9,5,110); print(r); d=[x for x in csv.DictReader(io.StringIO(r)) if float(x['period'])<10][0]
P,K=float(d['period']),float(d['semi_amplitude_primary']); vv,jd,sg,V=visits(vis,B[s]['ap']); p=Post(el[(s,B[s]['st'])],jd,V,sg); M,_=p.m(np.zeros((1,p.d))); sgn=S[s]['sgn']; w=1/sg**2; best=[]
Pe=float(d['period_error'])
for PP in np.linspace(P-3*Pe,P+3*Pe,61):
    a=2*np.pi*(jd-jd.mean())/PP; D=np.c_[np.ones(len(V)),sgn*M[0],np.cos(a),np.sin(a)]; C=np.linalg.inv(D.T@(D*w[:,None])); b=C@(D.T@(w*V)); best.append((np.hypot(b[2],b[3]),np.sqrt((C[2,2]+C[3,3])/2),(((V-D@b)**2)@w),PP))
k=max(best); print('3.94-day signal, free phase: largest amplitude over the period range %.2f+-%.2f km/s, Gaia DR3 gives %.2f; visits %d'%(k[0],k[1],K,len(V)),'median %.2f'%np.median([x[0] for x in best])); out['J12272628+2446569']=dict(period=P,dr3_amplitude=K,largest_amplitude=k[0],error=k[1])
json.dump(out,open('release/tables/extra_checks.json','w'),indent=1,default=float); print('RESULT extra')
