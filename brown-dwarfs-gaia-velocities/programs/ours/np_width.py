# RULE2 A: does the measured CCF width (CCFWHM) betray a twin? Calibrated on real pairs of Kounkel et al. 2021 with full orbits
import sys; sys.path.insert(0,'code'); from np_samp import *
import gzip,os,pickle
from scipy.stats import t as ST
from scipy.optimize import brentq
rng=np.random.default_rng(162)
def tsv(f,cols):
    H=None; out=[]
    for l in open(f):
        if l[0]=='#' or not l.strip(): continue
        a=l.rstrip('\n').split('\t')
        if H is None: H=[x.strip() for x in a]; ix=[H.index(c) for c in cols]; continue
        if a[0].strip().isdigit(): out.append([a[i].strip() if i<len(a) else '' for i in ix])
    return out
K=[r for r in tsv('data/rv/k21_table1.tsv',['ID','SBn','Per','T0','e','omega','RVel','K1','K2','e_K1','e_K2','qW']) if r[2] and r[7] and r[8] and r[1]=='2']
K={r[0]:[F(x) for x in r[2:]] for r in K}; print('real pairs with a full orbit',len(K))
R3=collections.defaultdict(list)
for a in tsv('data/rv/k21_table3.tsv',['ID','HJD','RVel1','RVel2']):
    if a[0] in K and a[2] and a[3]: R3[a[0]].append((F(a[1]),F(a[2]),F(a[3])))
def vv(o,t):
    P,T0,e,w,g,k1,k2=o[:7]; e=0 if np.isnan(e) else min(max(e,0),.95); w=np.radians(0 if np.isnan(w) else w); E=kepler(2*np.pi*(t-T0)/P,e); nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); c=np.cos(nu+w)+e*np.cos(w); return g+k1*c,g-k2*c
good_=[]
for s,o in K.items():
    a=np.array(R3[s]); 
    if len(a)<5: continue
    hj=a[:,0]+(2400000 if a[0,0]<1e6 else 0); v1,v2=vv(o,hj); d1=np.median(abs(a[:,1]-v1)+abs(a[:,2]-v2)); d2=np.median(abs(a[:,2]-v1)+abs(a[:,1]-v2)); 
    if min(d1,d2)<6: good_.append(s)
print('orbits that reproduce the published velocities',len(good_))
vis,el,B=load(); ids=json.load(open('data/ids16.json')); X_=json.load(open('data/xap.json')); mine={o['ap'] for o in X_}; want=mine|set(good_)
if not os.path.exists('data/wid.pkl'):
    W=collections.defaultdict(list); n=0
    for l in gzip.open('data/rv/ap_wid.tsv.gz','rt'):
        if l[:2]!='2M': continue
        n+=1; a=[x.strip() for x in l.rstrip('\n').split('\t')]
        if a[0] in want and len(a)>=7: W[a[0]].append((F(a[1]),F(a[2]),F(a[3]),F(a[4]),F(a[5]),F(a[6])))
    pickle.dump(dict(W),open('data/wid.pkl','wb')); print('rows read',n,'stars kept',len(W))
W=pickle.load(open('data/wid.pkl','rb'))
def SS(s): a=np.array(W.get(s,[])).reshape(-1,6); a=a[np.isfinite(a[:,1])&np.isfinite(a[:,2])&(a[:,2]<150)&(a[:,4]>10)]; return a,a[:,2]**2-a[:,1]**2
# single stars: ours with 4 or more visits and steady velocity
logg=collections.defaultdict(list); 
for q in vis: logg[q]=np.nanmedian([F(z['logg']) for z in vis[q]])
res=[];cD=[];cG=[]
for s in mine:
    a,S=SS(s)
    if len(a)<4 or np.std(a[:,5])>.35 or a[:,3].max()>1: continue
    c=np.median(S); (cD if logg[s]>3.8 else cG).append((c,np.median(a[:,1]))); f=np.sqrt(len(a)/(len(a)-1)); res+=[((x-c)*f,z) for x,z in zip(S,a[:,4])]
res=np.array(res); print('steady single stars: dwarfs',len(cD),'giants',len(cG),'visits',len(res)); edges=[10,30,60,100,180,1e5]; sigS=[max(1.4826*np.median(abs(res[(res[:,1]>=lo)&(res[:,1]<hi),0])),4) for lo,hi in zip(edges[:-1],edges[1:])]; print('noise of S by S/N',dict(zip(edges[:-1],np.round(sigS,1))),'| level c of dwarfs, percentiles 2,16,50,84,98',np.round(np.percentile([c for c,_ in cD],[2,16,50,84,98]),0),'giants',np.round(np.percentile([c for c,_ in cG],[2,16,50,84,98]),0))
sg_=lambda snr: np.array([sigS[max(np.searchsorted(edges,x,side='right')-1,0)] for x in np.atleast_1d(snr)]); cD=np.array([c for c,_ in cD]); cG=np.array([c for c,_ in cG])
# calibration slope and velocity weight on real pairs, dv below 25
cal=[]; perstar={}
for s in good_:
    a,S=SS(s)
    if not len(a): continue
    v1,v2=vv(K[s],a[:,0]+0.); dv=abs(v1-v2); m=dv<25; q=min(K[s][5]/K[s][6],K[s][6]/K[s][5]); lh=q**3.5
    if m.sum()>=1: perstar[s]=(q,dv[m],S[m],a[m],np.where(K[s][5]<=K[s][6],1,0)); 
    for i in np.where(m&(dv>4))[0]: pr=(v1[i],v2[i]) if K[s][5]<=K[s][6] else (v2[i],v1[i]); cal.append((q,dv[i],S[i],(a[i,5]-pr[0])/(pr[1]-pr[0]),a[i,3]))
cal=np.array(cal); print('real pairs with visits below 25 km/s',len(perstar),'visits',len(cal)); md=np.median(cD)
for lo,hi in ((.4,.7),(.7,.85),(.85,.95),(.95,1.01)):
    k=(cal[:,0]>=lo)&(cal[:,0]<hi)
    for d0,d1 in ((4,8),(8,12),(12,16),(16,20),(20,25)):
        j=k&(cal[:,1]>=d0)&(cal[:,1]<d1)
        if j.sum()>=4: qq=np.median(cal[j,0]); lh=qq**3.5; ex=5.545*lh/(1+lh)**2*np.median(cal[j,1]**2); print(f"q {lo:.2f}-{hi:.2f} dv {d0}-{d1}: visits {j.sum()}, S above single level {np.median(cal[j,2])-md:.0f} (theory {ex:.0f}), 16-84% {np.percentile(cal[j,2],16)-md:.0f} to {np.percentile(cal[j,2],84)-md:.0f}; velocity weight of the second star {np.median(cal[j,3]):.2f} (theory {lh/(1+lh):.2f})")
def slope(sel):
    x=[];y=[]
    for q,d,S,_,_ in cal[sel]: lh=q**3.5; x.append(5.545*lh/(1+lh)**2*d*d); y.append(S-md)
    x,y=np.array(x),np.array(y); return np.median(y/x) if len(x) else np.nan
g=slope((cal[:,0]>.7)&(cal[:,1]>10)&(cal[:,1]<20)); print('measured slope over theory, q above 0.7, dv 10 to 20: g = %.2f'%g)
def frozen(wid,dv):
    w0=np.nanmin(wid); ew=np.sqrt(w0**2+1.39*dv**2); er=ew.max()-ew.min(); mad=1.4826*np.nanmedian(abs(wid-np.nanmedian(wid)))+.1; ob=np.nanmax(wid)-np.nanmin(wid); return bool(er>=max(4*mad,1.5)),bool(er>=max(4*mad,1.5) and ob<.5*er),er,ob
LG=np.linspace(0,1,101); GG=min(g,1.)
def lwid(S,dv_of_l,snr,cs):
    s=sg_(snr); s=np.sqrt(s**2+(.03*np.maximum(S,0))**2); out=[]
    for i,lh in enumerate(LG): Bk=GG*5.545*lh/(1+lh)**2; z=(S[None,:]-cs[:,None]-Bk*dv_of_l[i][None,:]**2)/s; L=ST.logpdf(z,4).sum(1)-np.log(s).sum(); m=L.max(); out.append(m+np.log(np.mean(np.exp(L-m))))
    return np.array(out)
def chance(ln,odds=1.):  # similar stars (l_H 0.3..1) against dark (l_H 0)
    m=ln.max(); p=np.mean(np.exp(ln[LG>=.3]-m))*odds; return p/(p+np.exp(ln[0]-m))
# how often is a REAL pair missed
rows=collections.defaultdict(list); keys=list(perstar)
for s in keys:
    q,dv,S,a,_=perstar[s]
    if len(dv)<3: continue
    for _ in range(30):
        n=min(int(rng.integers(3,11)),len(dv)); k=rng.choice(len(dv),n,replace=False); able,miss,er,ob=frozen(a[k,2],dv[k]); l=lwid(S[k],[dv[k]]*101,a[k,4],cD if logg.get(s,4.5)>3.8 or True else cG); rows[(np.digitize(q,[.7,.85,.95]),int(np.digitize(dv[k].max(),[8,15])))].append((able,miss,chance(l)<.01,chance(l)<.1,s,chance(l)))
nm=['below 0.70','0.70 to 0.85','0.85 to 0.95','above 0.95']; dn=['below 8','8 to 15','15 to 25']; print('REAL PAIRS: share wrongly called "no twin"')
tot=collections.Counter()
for k in sorted(rows):
    r=rows[k]; print(f"mass ratio {nm[k[0]]}, largest dv {dn[k[1]]}: stars {len({x[4] for x in r})}, draws {len(r)} | frozen line {np.mean([x[1] for x in r]):.3f} | chance below 1 percent {np.mean([x[2] for x in r]):.3f}, below 10 percent {np.mean([x[3] for x in r]):.3f}")
allr=[x for k in rows if k[1]>=1 for x in rows[k]]; print('all with largest dv 8 to 25: draws',len(allr),'stars',len({x[4] for x in allr}),'frozen line wrong %.3f, below 1 percent wrong %.3f'%(np.mean([x[1] for x in allr]),np.mean([x[2] for x in allr])))
# the 16
S_=json.load(open('data/samp_A.json')); out={}; print('THE 16')
for s in ids:
    t=B[s]; r=el[(s,t['st'])]; v,jd,sg,V=visits(vis,t['ap']); sgn=S_[s]['sgn']; M1=t['M1']; p=Post(r,jd,V,sg); r2=np.random.default_rng(9); Y0=np.vstack([np.zeros((1,p.d)),r2.normal(size=(4000,p.d))]); c,ok=p.chi(Y0,float(sgn)); o=np.argsort(c+(Y0**2).sum(1)+1e9*~ok)[:3]; st=[np.zeros(p.d)]+[Y0[i] for i in o]
    a=p.run(float(sgn),sgn,st,r2); j=r2.choice(len(a[1]),400,p=a[1]); Yp=a[0][j]; X=par(Yp,p.v,p.A); w=np.array(W[t['ap']]); k=[int(np.argmin(abs(w[:,0]-x))) for x in jd]; assert max(abs(w[k,0]-jd))<.01; w=w[k]; g1=np.isfinite(w[:,2])&(w[:,4]>10); Sx=w[g1,2]**2-w[g1,1]**2; m=np.abs(curves(X,jd[g1])); M0=np.abs(p.m(Yp)[0]).mean(0)[g1]; a1=np.median(X[:,0]/X[:,1]); P=np.median(X[:,5]); lg=LG**(1/.65)
    def q_of(l):
        h=lambda q:(M1*(1+q))**(1/3)*(P/365.25)**(2/3)*(q/(1+q)-l/(1+l))-a1; return brentq(h,1e-4,4) if h(4)>0 else np.nan
    q=np.array([q_of(l) for l in lg]); beta=q/(1+q)-lg/(1+lg); fc=(q/(1+q)-LG/(1+LG))/beta; dv=[M0/b for b in beta]
    fgr=np.round(np.arange(min(-.6,np.nanmin(fc)-.05),1.61,.1),2); nz=.5*p.d*np.log(2*np.pi); lz=[p.run(float(sgn*f),sgn,st,r2,1500,3)[3]-nz if abs(f)>1e-6 else -.5*((V-(V@p.w)/p.w.sum())**2@p.w) for f in fgr]; lv=np.interp(fc,fgr,lz); lw=lwid(Sx,dv,w[g1,4],cD if t['logg']>3.8 else cG); od=3. if M1<.65 else 1.
    tot_=lv+lw; e=np.exp(tot_-tot_.max()); cum=np.cumsum(e)/e.sum(); lim=LG[np.searchsorted(cum,.95)]; iq=np.argmin(abs(q**3.5-LG)+100*(LG<.3)); ab,ex,er,ob=frozen(w[g1,2],M0/beta[iq])
    out[s]=dict(n=int(g1.sum()),dvmax=float((M0/beta[iq]).max()),qtw=float(q[iq]),ltw=float(LG[iq]),able=ab,frozen=ex,er=er,ob=ob,cw=float(chance(lw,od)),cv=float(chance(lv,od)),c=float(chance(tot_,od)),lim=float(lim),S=float(np.median(Sx)),need=float(GG*5.545*LG[iq]/(1+LG[iq])**2*np.median((M0/beta[iq])**2)),snr=float(np.median(w[g1,4])))
    x=out[s]; print(s,f"n {x['n']} twin would be q {x['qtw']:.2f} l_H {x['ltw']:.2f}, dv up to {x['dvmax']:.0f} km/s | width range seen {ob:.1f}, twin needs {er:.1f} -> frozen line {'NO TWIN' if ex else 'not able' if not ab else 'FAILS'} | S median {x['S']:.0f}, twin adds {x['need']:.0f} | chance of a twin: widths {x['cw']:.1e}, velocities {x['cv']:.1e}, both {x['c']:.1e} | light ratio below {lim:.2f} (95%)",flush=True)
json.dump(out,open('data/width16.json','w')); print('RESULT width',len(out))
