import sys; sys.path.insert(0,'code')
import numpy as np, csv, json, collections; from np_orb import *
from scipy.stats import chi2 as X2
S=sys.argv[1]; pre={'A':('data/el_','data/visits_blind.csv','data/visits_rv.csv','data/xap.json'),'B':('data/elB_','data/visitsB_blind.csv','data/visitsB_rv.csv','data/xapB.json')}[S]
rng=np.random.default_rng(2612); FG=np.round(np.arange(-8,8.001,.02),2); i1=[int(np.argmin(abs(FG-s))) for s in(1,-1)]; i0=int(np.argmin(abs(FG)))
vis=collections.defaultdict(list)
for a,b in zip(csv.DictReader(open(pre[1])),csv.DictReader(open(pre[2]))):
    assert a['ap']==b['ap'] and a['jd']==b['jd']; a['rv']=b['rv']; vis[a['ap']].append(a)
x={o['sid']:o for o in json.load(open(pre[3]))}
rows=[]; 
for f in ('main','supp'):
    try: rows+=list(csv.DictReader(open(pre[0]+f+'.csv')))
    except FileNotFoundError: pass
mass=collections.defaultdict(list)
for r in csv.DictReader(open(pre[0]+'mass.csv')): mass[r['source_id']].append(r)
def like(M,V,sg):
    "marginal ln L on the f grid (orbit draws averaged, system velocity integrated); best chi2"
    w=1/sg**2; W=w.sum(); m=M-(M@w)[:,None]/W; v=V-(V@w)/W; a=(m*m)@w; b=m@(v*w); c=(v*v)@w
    q=c-2*np.outer(b,FG)+np.outer(a,FG**2); mn=q.min(); L=np.log(np.mean(np.exp(-.5*(q-mn)),0)+1e-300)-.5*mn
    return L,c,np.min(np.where(a>0,c-b*b/np.maximum(a,1e-12),c)),q
def verdict(M,V,sg,wid,nc2,wtest):
    L,c0,cb,q=like(M,V,sg); s=0 if L[i1[0]]>=L[i1[1]] else 1; p=np.exp(L-L.max()); h=FG>=0 if s==0 else FG<=0; ph=np.where(h,p,0); ph/=ph.sum(); fh=abs((ph*FG).sum()); sf=np.sqrt((ph*FG**2).sum()-fh**2); fb=abs(FG[np.argmax(np.where(h,p,0))])
    l1=L[i1[s]]-L[i0]; tw=(abs(FG)>=.4)&(abs(FG)<=.7)&h; lt=L[i1[s]]-L[tw].max(); n=len(V); p1=X2.sf(q[:,i1[s]].min(),max(n-1,1)); pb=X2.sf(cb,max(n-2,1)); ltw=L[tw].max()
    if nc2: v='DOUBLE'
    elif l1>=8 and abs(fh-1)<=2*sf and sf<=.25 and (lt>=3 or wtest) and p1>1e-3: v='CONFIRMED'
    elif pb<1e-4: v='WRONG CURVE'
    elif l1<=-5 and fh+2*sf<.5: v='NO MOTION'
    elif fh-1>3*sf and fh>1.3: v='HEAVIER'
    elif .3<=fh<=.75 and L[i1[s]]<ltw-5 and L[i0]<ltw-5: v='TWIN'
    else: v='UNDECIDED'
    return v,dict(f=fh,sf=sf,fbest=fb,l1=l1,ltwin=lt,p1=p1,pbest=pb,s=s,ess=1/np.sum((lambda z:(z/z.sum())**2)(np.exp(-.5*(q[:,i1[s]]-q[:,i1[s]].min())))),chi1=q[:,i1[s]].min(),chi0=c0)
def m2dark(a1,P,M1):
    y=a1**3/(P/365.25)**2; m=np.full_like(a1,.05)
    for _ in range(80): m=(y*(M1+m)**2)**(1/3)
    return m*1047.57
out=[]; pool=[]; job=[]
for r in rows:
    if order(r) is None or r['source_id'] not in x: continue
    o=x[r['source_id']]; v=[q for q in vis[o['ap']] if 0<F(q['e'])<2 and F(q['jd'])>2455000 and np.isfinite(F(q['rv']))]
    if len(v)<3: continue
    t=np.array([F(q['jd']) for q in v]); sg=sig_apogee([F(q['e']) for q in v]); V=np.array([F(q['rv']) for q in v]); pool.append((t,V,sg))
    m0,Cm,K,ok,_=model(r,t,np.random.default_rng(1),300); D=power(m0,Cm+np.diag(sg**2))
    if not ok or not D>=3: continue
    job.append((r,o,v,t,sg,V,K,D))
chance=collections.Counter(); inj=collections.defaultdict(collections.Counter); np_=0
for r,o,v,t,sg,V,K,D in job:
    X,_=draws(r,20000,rng); g=(X[:,5]>.3*X[0,5])&(X[:,5]<3*X[0,5])&(X[:,1]>0)&(X[:,0]>0)&(X[:,3]<.985); g[0]=True; X=X[g]; M=np.array([curve(t,*z)[0] for z in X[:20000]])
    ms=[q for q in mass[r['source_id']] if 'ORBITAL' in q['combination_method'] or 'ASTRO' in q['combination_method']] or mass[r['source_id']]; M1=F(ms[0]['m1']) if ms and ms[0]['m1'] else 1.; M1e=max(.1*M1,(F(ms[0]['m1_upper'])-F(ms[0]['m1_lower']))/2 if ms and ms[0]['m1_upper'] and ms[0]['m1_lower'] else 0)
    wid=np.array([F(q['fwhm']) for q in v]); snr=np.array([F(q['snr']) for q in v]); nc2=any(F(q['ncomp'])>1 and F(q['snr'])>20 for q in v)
    arel=(2*M1)**(1/3)*(X[0,5]/365.25)**(2/3); dv=np.abs(M[0])*arel/(X[0,0]/X[0,1]); w0=np.nanmin(wid); ew=np.sqrt(w0**2+1.39*dv**2); er=ew.max()-ew.min(); mad=1.4826*np.nanmedian(abs(wid-np.nanmedian(wid)))+.1; obs=np.nanmax(wid)-np.nanmin(wid); wtest=bool(er>=max(4*mad,1.5) and obs<.5*er)
    vd,q=verdict(M,V,sg,wid,nc2,wtest); q1=np.array(like(M,V,sg)[3][:,i1[q['s']]]); wt=np.exp(-.5*(q1-q1.min())); M1d=np.maximum(rng.normal(M1,M1e,len(X)),.05)
    m2=m2dark(X[:,0]/X[:,1],X[:,5],M1d); k=rng.choice(len(X),4000,p=wt/wt.sum()); lo,md,hi=np.percentile(m2[k],[16,50,84]); g0=np.percentile(m2,[16,50,84])
    kind=('PLANET' if hi<13 else 'BROWN DWARF' if hi<80 else 'EDGE') if vd=='CONFIRMED' else ''
    # chance (only for D>=5), injections
    if D>=5:
        M_=M[:3000]
        for z in range(200):
            tt,VV,ss=pool[rng.integers(len(pool))]; k=rng.integers(len(VV),size=len(t)) if len(VV)<len(t) else rng.permutation(len(VV))[:len(t)]
            chance[('other',verdict(M_,VV[k],np.sqrt(sg**2),wid,False,wtest)[0])]+=1
        for z in range(20 if len(t)>3 else 0): chance[('shuffled',verdict(M_,V[rng.permutation(len(V))],sg,wid,False,wtest)[0])]+=1
        for lab,ff in (('dark',1),('twin',.55),('still',0)):
            for z in range(20): kk=rng.integers(len(M)); inj[lab][verdict(M_,rng.choice([-1,1])*ff*M[kk]+rng.normal(size=len(t))*sg,sg,wid,False,False)[0]]+=1
    out.append(dict(sid=r['source_id'],ap=o['ap'],st=r['solution_type'],G=o['G'],P=X[0,5],e=X[0,3],K=K,D=D,n=len(t),span=t.max()-t.min(),verdict=vd,kind=kind,m2=md,m2lo=lo,m2hi=hi,m2gaia=g0[1],M1=M1,M1e=M1e,sig=F(r['significance']),plow=max([F(z['lowmass_candidate_hrd_proba']) for z in mass[r['source_id']] if z['lowmass_candidate_hrd_proba']]+[-1]),logg=float(np.median([F(z['logg']) for z in v])),wexp=er,wobs=obs,wtest=wtest,rms=float(np.std(V)),cand=o.get('cand',''),known=o.get('known',''),**{k:float(z) for k,z in q.items()}))
json.dump(out,open(f'data/test_{S}.json','w'),default=float)
print('tested orbits',len(out),'stars',len({o['sid'] for o in out}),'D>=5',len({o['sid'] for o in out if o['D']>=5}))
for lab in ('other','shuffled'): c={k[1]:n for k,n in chance.items() if k[0]==lab}; print('chance',lab,sum(c.values()),c)
for lab in inj: print('injected',lab,dict(inj[lab]))
print('verdicts D>=5',collections.Counter(o['verdict']+(' '+o['kind'] if o['kind'] else '') for o in out if o['D']>=5)); print('verdicts 3-5',collections.Counter(o['verdict']+(' '+o['kind'] if o['kind'] else '') for o in out if o['D']<5)); print('RESULT test',S)
