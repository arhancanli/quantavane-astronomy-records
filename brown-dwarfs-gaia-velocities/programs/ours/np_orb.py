# program 1: velocity curve predicted by the Gaia orbit alone, with its full covariance (order of parameters: official DR4 datamodel, nss_two_body_orbit, field bit_index)
import numpy as np
F=lambda x: float(x) if x not in ('',None,'NaN','null') else np.nan
REF=2457936.875  # J2017.5 as Julian day
NM=dict(ra=0,dec=1,parallax=2,pmra=3,pmdec=4)
O12=['ra','dec','parallax','pmra','pmdec','semi_major_axis','arg_periastron','pos_ascending_node','inclination','eccentricity','period','t_periastron']
O17=['ra','dec','parallax','pmra','pmdec','a_thiele_innes','b_thiele_innes','f_thiele_innes','g_thiele_innes','eccentricity','period','t_periastron','semi_major_axis','arg_periastron','pos_ascending_node','inclination','astrometric_jitter']
def order(r):
    if r['solution_type']=='OrbitalAlternative': return O17
    if r['solution_type'] in('Orbital','OrbitalPoorlyConstrained'):
        if r['subtype']=='Circular': return [p for p in O12 if p not in('arg_periastron','eccentricity')]
        if r['subtype']=='Faceon': return [p for p in O12 if p not in('inclination','pos_ascending_node')]
        return O12
    if r['solution_type']=='AstroSpectroSB1':
        o=O12[:9]+['semi_amplitude_primary','center_of_mass_velocity']+O12[9:]
        return o if r['subtype']!='Circular' else [p for p in o if p not in('arg_periastron','eccentricity')]
    return None
def kepler(M,e):
    M=np.mod(M+np.pi,2*np.pi)-np.pi; E=M+e*np.sin(M)
    for _ in range(60):
        d=(E-e*np.sin(E)-M)/(1-e*np.cos(E)); E=E-d
        if np.max(np.abs(d))<1e-10: break
    return E
def curve(t,a,plx,inc,e,w,P,T0):
    "km/s; star velocity if the light centre is the star; sign of the node unknown"
    e=np.clip(e,0,.985); E=kepler(2*np.pi*(t-REF-T0)/P,e); nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
    K=29.7847*a/plx*np.sin(inc)/(P/365.25*np.sqrt(1-e*e)); return K*(np.cos(nu+w)+e*np.cos(w)),K
KEY=['semi_major_axis','parallax','inclination','eccentricity','arg_periastron','period','t_periastron']
def draws(r,n,rng):
    o=order(r); v=np.array([F(r.get(p,'')) for p in KEY]); v[3]=0 if np.isnan(v[3]) else v[3]; v[4]=0 if np.isnan(v[4]) else v[4]
    c=[F(x) for x in r['correlations'].strip('()[]{} ').replace('"','').split(',')] if r['correlations'] else []
    m=len(o); C=np.eye(m); ok=len(c)==m*(m-1)//2 and np.all(np.isfinite(c))
    if ok:
        k=0
        for j in range(1,m):
            for i in range(j): C[i,j]=C[j,i]=c[k]; k+=1
    s=np.array([F(r.get(p+'_error','')) for p in o]); s[~np.isfinite(s)]=0
    S=C*np.outer(s,s); idx=[o.index(p) if p in o else None for p in KEY]; X=np.tile(v,(n,1))
    q=[k for k,i in enumerate(idx) if i is not None]; sub=S[np.ix_([idx[k] for k in q],[idx[k] for k in q])]
    w,U=np.linalg.eigh((sub+sub.T)/2); X[:,q]+=rng.normal(size=(n,len(q)))@(U*np.sqrt(np.maximum(w,0))).T; X[0]=v
    X[:,2]=np.radians(X[:,2]); X[:,4]=np.radians(X[:,4]); return X,ok
def model(r,t,rng,n=600):
    X,ok=draws(r,n,rng); good=(X[:,5]>.3*X[0,5])&(X[:,5]<3*X[0,5])&(X[:,1]>0)&(X[:,0]>0)&(X[:,3]<.985); good[0]=True; X=X[good]
    m=np.array([curve(t,x[0],x[1],x[2],x[3],x[4],x[5],x[6])[0] for x in X]); K=curve(t[:1],*[X[0][k] for k in(0,1,2,3,4,5,6)])[1]
    d=m-m[0]; return m[0],(d.T@d)/len(d),K,ok,m
def sig_apogee(e): return np.sqrt((3.5*np.asarray(e)**1.2)**2+0.072**2)   # DR17 visit errors are too small: Brown+ 2021 rule
def power(m0,C):
    "expected significance of f=1 against f=0, velocity of the system free"
    W=np.linalg.inv(C); o=np.ones(len(m0)); a=m0@W@m0; b=o@W@m0; c=o@W@o; return np.sqrt(max(a-b*b/c,0))
