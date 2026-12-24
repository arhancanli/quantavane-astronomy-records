# referee 3, own code: orbit reader, Kepler solver, prior-aware fit (Gaia covariance as prior), all 265 stars
import csv,json,math,collections,os
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2 as X2
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data','')
def F(x):
    try: return float(x)
    except (TypeError,ValueError): return math.nan
CAMP='ra dec parallax pmra pmdec semi_major_axis arg_periastron pos_ascending_node inclination eccentricity period t_periastron'.split()
SB=CAMP[:9]+['semi_amplitude_primary','center_of_mass_velocity']+CAMP[9:]
ALT='ra dec parallax pmra pmdec a_thiele_innes b_thiele_innes f_thiele_innes g_thiele_innes eccentricity period t_periastron semi_major_axis arg_periastron pos_ascending_node inclination astrometric_jitter'.split()
KEY='semi_major_axis parallax inclination eccentricity arg_periastron period t_periastron'.split(); U=np.array([1,1,math.pi/180,1,math.pi/180,1,1.])
def names(r):
    st,su=r['solution_type'],r['subtype']
    if st=='OrbitalAlternative': return ALT
    o=SB if st=='AstroSpectroSB1' else CAMP if st in('Orbital','OrbitalPoorlyConstrained') else None
    if o and su=='Circular': o=[p for p in o if p not in('arg_periastron','eccentricity')]
    if o and su=='Faceon': o=[p for p in o if p not in('inclination','pos_ascending_node')]
    return o
def prior(r):
    o=names(r); c=np.array([F(x) for x in r['correlations'].replace('"','').strip('()[]{} ').split(',')]); n=len(o); assert len(c)==n*(n-1)//2,(len(c),n)
    C=np.eye(n); il=np.tril_indices(n,-1); C[il]=c; C=np.tril(C,-1)+np.tril(C,-1).T+np.eye(n)
    mu=np.nan_to_num(np.array([F(r[k]) for k in KEY]))*U; sd=np.nan_to_num(np.array([F(r[k+'_error']) if k in o else 0. for k in KEY]))*U
    S=np.zeros((7,7)); ix=[i for i,k in enumerate(KEY) if k in o]; jj=[o.index(KEY[i]) for i in ix]; S[np.ix_(ix,ix)]=C[np.ix_(jj,jj)]*np.outer(sd[ix],sd[ix])
    sc=np.where(sd>0,sd,1); w,V=np.linalg.eigh(S/np.outer(sc,sc)); k=w>1e-9; return mu,(sc[:,None]*V[:,k]*np.sqrt(w[k]))   # x = mu + L y
def ecc(M,e):
    M=np.mod(M+np.pi,2*np.pi)-np.pi; E=np.where(e>.8,np.pi*np.sign(M),M+e*np.sin(M))
    for _ in range(50):
        d=(E-e*np.sin(E)-M)/(1-e*np.cos(E)); E=E-np.clip(d,-1,1)
        if np.max(np.abs(d))<1e-9: break
    return E
def rv(p,t):
    p=np.atleast_2d(p); a,pl,i,e,w,P,T=[p[:,[k]] for k in range(7)]; e=np.clip(e,0,.985); P=np.maximum(P,.05); E=ecc(2*np.pi*(t[None]-2457936.875-T)/P,e)
    c=(np.cos(E)-e)/(1-e*np.cos(E)); s=np.sqrt(1-e*e)*np.sin(E)/(1-e*np.cos(E)); K=2*np.pi*149597870.7/86400*np.maximum(a,1e-6)/np.maximum(pl,1e-3)*np.sin(i)/(P*np.sqrt(1-e*e)); return K*(np.cos(w)*c-np.sin(w)*s+e*np.cos(w))
class Star:
    def __init__(s,r,t,v,e): s.mu,s.L=prior(r); s.t,s.v,s.e=t,v,e; s.w=1/e**2; s.d=s.L.shape[1]
    def resb(s,Y,f):
        X=s.mu+Y@s.L.T; m=np.reshape(f,(-1,1))*rv(X,s.t); g=((s.v-m)@s.w)/s.w.sum(); pen=np.stack([np.maximum(0,X[:,3]-.985)*200,np.maximum(0,-X[:,3])*200,np.maximum(0,.1*s.mu[1]-X[:,1])/s.mu[1]*50],1); return np.hstack([(s.v-m-g[:,None])/s.e,Y,pen])
    def res(s,y,f): return s.resb(np.atleast_2d(y),f)[0]
    def jac(s,y,f,free=0,sg=1,h=1e-5):
        n=s.d+free; Z=np.repeat(np.r_[y,[f] if free else []][None],2*n,0); Z[np.arange(n),np.arange(n)]+=h; Z[n+np.arange(n),np.arange(n)]-=h; r=s.resb(Z[:,:s.d],sg*Z[:,-1] if free else np.full(2*n,f)); return ((r[:n]-r[n:])/(2*h)).T
    def starts(s,f,rng,n=20000,k=5):
        Y=rng.normal(size=(n,s.d)); Y[0]=0; X=s.mu+Y@s.L.T; ok=(X[:,3]<.985)&(X[:,3]>=-.02)&(X[:,1]>0)&(X[:,0]>0)&(X[:,5]>.3*s.mu[5])
        m=rv(X,s.t); m=m-(m@s.w)[:,None]/s.w.sum(); v=s.v-(s.v@s.w)/s.w.sum(); q=((v-f*m)**2)@s.w; return [np.zeros(s.d)]+[Y[i] for i in np.argsort(q+(Y**2).sum(1)+1e9*~ok)[:k]]+[Y[i] for i in np.argsort(q+1e9*~ok)[:2]],q[ok].min()
    def fixed(s,f,st):
        u=[least_squares(s.res,y,jac=lambda y,f: s.jac(y,f),args=(f,),max_nfev=150) for y in st]; b=min(u,key=lambda z:z.cost); return 2*b.cost,b.x
    def free(s,sg,st):
        g=lambda z: s.res(z[:-1],sg*z[-1]); u=[least_squares(g,np.r_[np.clip(y,-39,39),f0],jac=lambda z: s.jac(z[:-1],z[-1],1,sg),max_nfev=150,bounds=(np.r_[-np.full(s.d,40.),0],np.r_[np.full(s.d,40.),60.])) for y,f0 in st]; b=min(u,key=lambda z:z.cost)
        C=np.linalg.pinv(b.jac.T@b.jac); return 2*b.cost,b.x[-1],math.sqrt(max(C[-1,-1],0)),b.x[:-1]
sigA=lambda e: np.sqrt((3.5*np.asarray(e)**1.2)**2+.072**2)
def epochs(t,gap=15): t=np.sort(t); return 1+int((np.diff(t)>gap).sum())
def load():
    vis=collections.defaultdict(list)
    for S in('','B'):
        seen=set(vis)
        for a,b in zip(csv.DictReader(open(D+f'visits{S}_blind.csv')),csv.DictReader(open(D+f'visits{S}_rv.csv'))):
            assert a['ap']==b['ap'] and a['jd']==b['jd']
            if a['ap'] in seen: continue
            a['rv']=b['rv']; vis[a['ap']].append(a)
    el={}
    for S in('el','elB'):
        for g in('main','supp'):
            if os.path.exists(D+f'{S}_{g}.csv'):
                for r in csv.DictReader(open(D+f'{S}_{g}.csv')): el.setdefault((r['source_id'],r['solution_type']),r)
    R=list(csv.DictReader(open(D+'../release/tables/all_265_stars.csv'))); T={}
    for S in 'AB':
        by=collections.defaultdict(list)
        for t in json.load(open(D+f'test_{S}.json')): by[t['sid']].append(t)
        for k,v in by.items(): T[(S,k)]=max(v,key=lambda t:t['sig'])
    return vis,el,R,T
def good(vis,ap):
    v=[q for q in vis[ap] if 0<F(q['e'])<2 and F(q['jd'])>2455000 and np.isfinite(F(q['rv']))]; o=np.argsort([F(q['jd']) for q in v]); v=[v[i] for i in o]; g=lambda k: np.array([F(q[k]) for q in v]); return v,g('jd'),sigA(g('e')),g('rv')
