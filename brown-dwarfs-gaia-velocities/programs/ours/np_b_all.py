# set B: epochs, second program (the referee's ensemble sampler), swap rate per star, real pairs of red dwarfs. Uses check2/npc_vel.py and npc_swap.py as they are
import sys,os,json,csv,collections,gzip,math,pickle; H='./'; sys.path.insert(0,H+'check2'); os.chdir(H+'check2')
import numpy as np; from npc_vel import *; from npc_swap import jac,test
IB=json.load(open(D+'idsB19.json')); B={}; V=collections.defaultdict(list); el={}
for S,p,vv in (('A','el_','visits'),('B','elB_','visitsB')):
    for t in json.load(open(D+f'test_{S}.json')):
        if t['sid'] not in B or t['sig']>B[t['sid']]['sig']: B[t['sid']]=dict(t,S=S)
    for g in('main','supp'):
        for r in csv.DictReader(open(D+p+g+'.csv')): el[(r['source_id'],r['solution_type'])]=r
    for a,b in zip(csv.DictReader(open(D+vv+'_blind.csv')),csv.DictReader(open(D+vv+'_rv.csv'))):
        e=F(a['e']); rv=F(b['rv'])
        if 0<e<2 and np.isfinite(rv) and F(a['jd'])>2455000: V[a['ap']].append((F(a['jd']),rv,float(sv(e)),a['teff']))
O={}
for s,t in B.items():
    r=el.get((s,t['st'])); o=orbit(r) if r else None
    if o is not None and np.isfinite(o[0]).all(): O[s]=o
print('orbits to swap',len(O)); out={}; rng=np.random.default_rng(8)
for s in IB:
    t=B[s]; d=np.array(sorted([x[:3] for x in V[t['ap']]])); g=groups(d[:,0]); ng=int(g.max()+1); mu,L,_=O[s]; res={}
    for sign in(1.,-1.): ch,be=ens(sign,0,mu,L,d[:,0],d[:,1],d[:,2],rng,ns=700); res[sign]=(be[0],ch)
    sign=max(res,key=lambda k:res[k][0]); ch=res[sign][1]; p=mu+ch@L.T; cf,_=ens(sign,1,mu,L,d[:,0],d[:,1],d[:,2],rng,ns=1600); a1=p[:,0]/p[:,1]; pc=[float(x) for x in np.percentile(a1,[16,50,84])]
    n=k=0
    for q in O:
        if q==s: continue
        m2,J2=jac(O[q][0],O[q][1],d[:,0]); Dq=math.sqrt(((m2-m2.mean())**2/d[:,2]**2).sum())
        if Dq<3 or not np.isfinite(Dq): continue
        try: z=test(m2,J2,d[:,1],d[:,2],True)
        except np.linalg.LinAlgError: continue
        n+=1; k+=int(z[0])
    teff=np.median([F(x[3]) for x in V[t['ap']]]); ms={fr:[float(x) for x in np.percentile(msolve(a1,p[:,5],np.maximum(t['M1']*(1+fr*rng.normal(size=len(p))),.03)),[2.3,15.9,50,84.1,97.7])] for fr in(.10,.15)}
    out[s]=dict(ap=t['ap'],n=len(d),ng=ng,f=float(cf[:,7].mean()),sf=float(cf[:,7].std()),swap=[k,n],teff=float(teff),M1=t['M1'],m10=ms[.10],m15=ms[.15],a1=pc,P=float(np.median(p[:,5])),D=t['D'],st=t['st'],jd=list(d[:,0]),v=list(d[:,1]),sg=list(d[:,2]),sign=sign)
    print(s,t['ap'],f"visits {len(d)} epochs {ng} f {cf[:,7].mean():.2f}+-{cf[:,7].std():.2f} swap {k}/{n} = {100*k/max(n,1):.1f}% Teff {teff:.0f} M1 {t['M1']:.2f} M {' '.join('%.0f'%x for x in ms[.10])}",flush=True); json.dump(out,open(D+'b_all.json','w'))
print('RESULT ball',len(out))
