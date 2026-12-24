# referee program: own Kepler solver (Newton-Halley on eccentric anomaly), own covariance reader, own ensemble sampler; raw visits straight from the VizieR table
import gzip,csv,json,math,sys,os,collections
import numpy as np
D='../data/'; F=lambda x: float(x) if x not in ('','None','NaN','null',None) else math.nan
IDS='2107203009456314496 6737030660529219840 2688446499898182016 1463814468970812032 1424342272115487488 1095314693111048704 3265783734767056640 1464103812327049984 1456486911165988736 2052173380209489408 5280169679163034368 479078523559577216 151308060002171136 3133713520479205376'.split()
NM='KOI-7151;U295-214952;BD+00 4734;U591-051095;T3497-315-1;U783-020058;U448-004274;BD+29 2346;U607-048626;T3135-468-1;U3 45-27542;U769-029924;HG 8-6;U487-026151'.split(';')
def raw(aps):
    if os.path.exists('raw14.json'): return json.load(open('raw14.json'))
    o=collections.defaultdict(list); n=0
    for l in gzip.open(D+'rv/ap_vis.tsv.gz','rt'):
        n+=1
        k=l.split('\t',1)[0].strip()
        if k in aps: o[k].append([x.strip() for x in l.rstrip('\n').split('\t')])
    print('raw rows read',n); json.dump(o,open('raw14.json','w')); return o
BASE='ra dec parallax pmra pmdec semi_major_axis arg_periastron pos_ascending_node inclination eccentricity period t_periastron'.split()
SPEC=BASE[:9]+['semi_amplitude_primary','center_of_mass_velocity']+BASE[9:]
ALT='ra dec parallax pmra pmdec a_thiele_innes b_thiele_innes f_thiele_innes g_thiele_innes eccentricity period t_periastron semi_major_axis arg_periastron pos_ascending_node inclination astrometric_jitter'.split()
Q='semi_major_axis parallax inclination eccentricity arg_periastron period t_periastron'.split()
def orbit(r):
    c=np.array([F(x) for x in r['correlations'].strip('()[]{} "').split(',')]); n=int(round((1+math.sqrt(1+8*len(c)))/2)); o={12:BASE,14:SPEC,17:ALT}.get(n)
    if o is None: return None
    C=np.eye(n); k=0
    for j in range(n):
        for i in range(j): C[i,j]=C[j,i]=c[k]; k+=1
    ix=[o.index(q) for q in Q]; u=np.array([1,1,math.pi/180,1,math.pi/180,1,1.]); mu=np.array([F(r[q]) for q in Q])*u; sd=np.array([F(r[q+'_error']) for q in Q])*u; mu[~np.isfinite(mu)]=0; sd[~np.isfinite(sd)]=0
    S=C[np.ix_(ix,ix)]*np.outer(sd,sd); w,U=np.linalg.eigh(S/np.outer(sd+1e-30,sd+1e-30)*1.0); L=(U*np.sqrt(np.maximum(w,0)))*1.0; return mu,sd[:,None]*L,S
def kep(M,e):
    M=np.mod(M+np.pi,2*np.pi)-np.pi; E=M+e*np.sin(M)/(1-np.sin(M+e)+np.sin(M)+1e-12)*0+M*0+e*np.sin(M)
    for _ in range(40):
        s=e*np.sin(E); c=e*np.cos(E); f=E-s-M; d=1-c; E=E-np.clip(f/(d-.5*f*s/d),-1,1)
    return E
def vel(p,t):  # p (...,7), t (n) -> km/s along the line of sight, dark companion
    p=np.atleast_2d(p); a,pl,i,e,w,P,T=[p[:,k][:,None] for k in range(7)]; e=np.clip(e,0,.98); E=kep(2*np.pi*(t[None]-2457936.875-T)/P,e); nu=2*np.arctan(np.sqrt((1+e)/(1-e))*np.tan(E/2)); K=2*np.pi*149597870.7/86400*(a/pl)*np.sin(i)/(P*np.sqrt(1-e*e)); return K*(np.cos(nu+w)+e*np.cos(w))
sv=lambda e: np.sqrt((3.5*e**1.2)**2+.072**2)
def lnp(Y,f,mu,L,t,v,s):
    p=mu+Y@L.T; bad=(p[:,3]<0)|(p[:,3]>.98)|(p[:,5]<.2*mu[5])|(p[:,0]<=0)|(p[:,1]<=0); m=np.asarray(f).reshape(-1,1)*vel(p,t); w=1/s**2; g=((v-m)@w)/w.sum(); return np.where(bad,-1e30,-.5*(((v-m-g[:,None])**2)@w)-.5*(Y**2).sum(1)),-0
def ens(sg,free,mu,L,t,v,s,rng,nw=48,ns=2500):  # stretch-move ensemble; f=sg fixed or free
    d=7+free; Z=rng.normal(size=(nw*60,d))*.8
    if free: Z[:,7]=np.abs(1+.4*rng.normal(size=len(Z)))
    ll=lambda Z: np.where((Z[:,7]>0)&(Z[:,7]<8) if free else True,lnp(Z[:,:7],sg*Z[:,7] if free else sg,mu,L,t,v,s)[0],-1e30)
    q=ll(Z); o=np.argsort(-q)[:nw]; Z=Z[o]; q=q[o]; keep=[]; best=(-1e99,None)
    for k in range(ns):
        for h in (0,1):
            A=np.arange(h,nw,2); B=np.arange(1-h,nw,2); z=((rng.random(len(A))+1)**2)/2; J=B[rng.integers(len(B),size=len(A))]; Y=Z[J]+z[:,None]*(Z[A]-Z[J]); l=ll(Y); ok=np.log(rng.random(len(A)))<(d-1)*np.log(z)+l-q[A]; Z[A[ok]]=Y[ok]; q[A[ok]]=l[ok]
        if q.max()>best[0]: best=(q.max(),Z[q.argmax()].copy())
        if k>ns*.4 and k%5==0: keep.append(Z.copy())
    return np.concatenate(keep),best
def msolve(a,P,M1):
    g=a**3/(P/365.25)**2; m=np.full_like(a,.05)
    for _ in range(60): x=m**3-g*(M1+m)**2; m=np.maximum(m-x/(3*m*m-2*g*(M1+m)),1e-5)
    return m*1047.57
def groups(t,gap=15):
    o=np.argsort(t); g=np.zeros(len(t),int); k=0
    for a,b in zip(o[:-1],o[1:]): k+=t[b]-t[a]>gap; g[b]=k
    return g
if __name__=='__main__':
    T={t['sid']:t for t in json.load(open(D+'test_A.json')) if t['sid'] in IDS}; el={(r['source_id'],r['solution_type']):r for g in('main','supp') for r in csv.DictReader(open(D+f'el_{g}.csv')) if r['source_id'] in IDS}
    # the lane keeps the solution of the higher significance
    B={}
    for t in json.load(open(D+'test_A.json')):
        if t['sid'] in IDS and (t['sid'] not in B or t['sig']>B[t['sid']]['sig']): B[t['sid']]=t
    R=raw({t['ap'] for t in B.values()}); rng=np.random.default_rng(5); out={}
    for s,nm in zip(IDS,NM):
        t=B[s]; rows=R[t['ap']]; nall=len(rows); x=[(F(r[1]),F(r[2]),F(r[3]),r[7],r[10] if len(r)>10 else '',F(r[4])) for r in rows]; use=[r for r in x if 0<r[2]<2 and np.isfinite(r[1]) and r[0]>2455000]; drop=[r for r in x if r not in use]
        jd=np.array([r[0] for r in use]); v=np.array([r[1] for r in use]); sg=sv(np.array([r[2] for r in use])); r=el[(s,t['st'])]; mu,L,S=orbit(r); g=groups(jd); ng=g.max()+1
        w=1/sg**2; chi0=(((v-(v@w)/w.sum())**2)@w); res={}
        for sign in (1.,-1.): ch,be=ens(sign,0,mu,L,jd,v,sg,rng,ns=700); m=vel(mu+be[1][None,:7]@L.T,jd)[0]*sign; gg=((v-m)@w)/w.sum(); res[sign]=(be[0],((v-m-gg)**2)@w,ch)
        sign=max(res,key=lambda k:res[k][0]); ch=res[sign][2]; p=mu+ch@L.T; M1=t['M1']; giant=t['logg']<3.5; ms={}
        for fr in (.10,.15): ms[fr]=np.percentile(msolve(p[:,0]/p[:,1],p[:,5],np.maximum(M1*(1+(max(fr,.2) if giant else fr)*rng.normal(size=len(p))),.05)),[2.3,15.9,50,84.1,97.7])
        cf,bf=ens(sign,1,mu,L,jd,v,sg,rng,ns=1600); fm,fs=cf[:,7].mean(),cf[:,7].std()
        # group-averaged numbers: what is left when visits of one stay count once
        vg=np.array([np.average(v[g==k],weights=w[g==k]) for k in range(ng)]); mr=np.ptp(vg)
        out[s]=dict(name=nm,st=t['st'],n=len(use),nall=nall,ng=int(ng),sign=sign,chi0=chi0,chi1=res[sign][1],pen=-2*res[sign][0]-res[sign][1],dl=res[sign][0]+.5*chi0,dopp=res[sign][0]-res[-sign][0],f=fm,sf=fs,m10=list(ms[.10]),m15=list(ms[.15]),jd=list(jd),v=list(v),sg=list(sg),g=[int(k) for k in g],tel=dict(collections.Counter(q[3] for q in use)),M1=M1,logg=t['logg'],range=mr)
        o=out[s]; print(f"{nm:13s} {t['st'][:12]:12s} visits {nall} used {len(use)} dropped {[(d[1],d[2]) for d in drop]} epochs {ng} tel {o['tel']} range {mr:.2f} | still chi2 {chi0:.0f} dark chi2 {o['chi1']:.1f} (orbit pull {o['pen']:.1f}) lnL gain {o['dl']:.1f} vs other sign {o['dopp']:.1f} | f {fm:.2f}+-{fs:.2f} | M {' '.join('%.0f'%q for q in ms[.1])} | 15%: {' '.join('%.0f'%q for q in ms[.15])}",flush=True)
    json.dump(out,open('vel.json','w')); print('RESULT vel',len(out))
