# step 1 (always): tests T1-T3 and power from injections. step 2 (argument 'open', only if tests pass): the nine O4c events.
import sys; sys.path.insert(0,__file__.rsplit('/',1)[0])
import json,os,numpy as np,combine as C
H=C.H; T=json.load(open(H+'/data/targets.json')); LV={v[0]:v for v in json.load(open(H+'/data/lvk_table.json'))}; out={}
new=[d['name'] for d in T if d['group']=='o4c' and d['pass']]; ctrl=[d['name'] for d in T if d['group']=='ctrl']
S=lambda n,t='': np.load(f'{H}/data/on/{n}{t}.npz')['s']
def pr(k,v): out[k]=v; print(k,v)
# T1
n=ok=0
for c in ctrl:
    if not os.path.exists(f'{H}/data/on/{c}.npz'): continue
    m=np.median(S(c)[:,5]); v=LV.get(c) or LV[c[:8]]; n+=1; ok+=(v[5]-v[7]<=m<=v[5]+v[6])
pr('T1',f'{ok} of {n} control events inside the LVK 90% interval')
# T2 + per-injection bias
g=C.inj('gr'); cov=[];med=[];w=[]
for e,v in g.items():
    for f in v: s=np.load(f)['s'][:,5]; a,m,b=np.percentile(s,[5,50,95]); cov.append(a<=0<=b); med.append(m); w.append(((b-a)/3.29)**-2)
med=np.array(med);w=np.array(w); pr('T2',f'coverage of 0 by the 90% interval: {np.mean(cov):.3f} of {len(cov)} injections; mean single-event median {med.mean():+.3f} +- {med.std()/len(med)**.5:.3f}')
x,f,Q=C.pseudo(g); b,s=x.mean(),x.std(); lo=[]
rng=np.random.default_rng(5)
for _ in range(60):  # error of b from the finite number of injections
    gg={e:[v[i] for i in rng.integers(0,len(v),len(v))] for e,v in g.items()}; lo.append(C.pseudo(gg,60,int(rng.integers(1e9)))[0].mean())
pr('GR pseudo-catalogues (9 events)',f'n_inj/event {[len(v) for v in g.values()]}; joint dtau mean b={b:+.3f} (+-{np.std(lo):.3f}) scatter s={s:.3f}; 95% point {np.percentile(x,95):+.3f}; dfreq mean {f.mean():+.4f} s {f.std():.4f}; nominal GR quantile >0.95 in {np.mean(Q>.95):.3f} (ideal .05), >0.98 in {np.mean(Q>.98):.3f}')
t3=C.inj('t3')
if t3: y=C.pseudo(t3,600)[0]; pr('T3',f'dtau=+0.3 injections combine to {y.mean():+.3f} (s {y.std():.3f}); shift {y.mean()-b:+.3f}; response {(y.mean()-b)/.3:.2f}')
resp=(C.pseudo(t3,600)[0].mean()-b)/.3 if t3 else 1.
from math import erf
pw=lambda t:.5*(1+erf((b+resp*t-np.percentile(x,95))/s/2**.5)); pr('power',f'chance of COMES BACK if the truth is +0.11: {pw(.11):.2f}; if +0.09: {pw(.09):.2f}; if +0.17: {pw(.17):.2f}')
gc=C.inj('grc')
if gc: xc,fc,Qc=C.pseudo(gc,1000); pr('O4b-like GR catalogues',f'{len(gc)} events, n {[len(v) for v in gc.values()]}: joint dtau mean {xc.mean():+.3f} scatter {xc.std():.3f}; nominal GR quantile >0.98 in {np.mean(Qc>.98):.3f}')
zx,ze=C.inj('zx'),C.inj('ze')
if ze:
    d=np.array([np.median(np.load(f)['s'][:,5])-np.median(np.load(f.replace('/ze_','/zx_'))['s'][:,5]) for v in ze.values() for f in v]); X=C.pseudo(ze,400)[0]; X0=C.pseudo(zx,400)[0]; pr('waveform systematic',f'{len(d)} pairs: median shift {np.median(d):+.3f}, mean {d.mean():+.3f} +- {d.std()/len(d)**.5:.3f}; combined {X0.mean():+.3f} (own model) vs {X.mean():+.3f} (SEOBNRv4PHM)')
if 'open' in sys.argv:
    K={n_:C.logL(S(n_)) for n_ in new}; r=C.stats(sum(K.values())); X=r['t'][1]
    for n_ in new: s_=S(n_); a=np.percentile(s_[:,5],[5,50,95]); q=np.percentile(s_[:,4],[5,50,95]); print('  %-16s dtau %+.2f +%.2f -%.2f   dfreq %+.3f +%.2f -%.2f'%(n_,a[1],a[2]-a[1],a[1]-a[0],q[1],q[2]-q[1],q[1]-q[0]),'SNR %.1f'%np.sqrt(np.load(f'{H}/data/on/{n_}.npz')['r2'].sum(1).max()))
    pr('O4C RESULT',f"joint dtau 5/50/95 {np.round(r['t'],3)} dfreq {np.round(r['f'],3)} nominal GR quantile {r['Q']:.3f}; x={X:+.3f}; x-b={X-b:+.3f} +- {s:.3f}; bias- and response-corrected {(X-b)/resp:+.3f} +- {s/resp:.3f}; p(GR catalogue >= x)={np.mean(x>=X):.3f}")
    v='COMES BACK' if X>np.percentile(x,95) else ('DISFAVOURED' if X-b<.11-1.645*s else 'UNDECIDED'); pr('VERDICT',v)
    pr('leave one out',{n_:round(C.stats(sum(K[k] for k in K if k!=n_))['t'][1],3) for n_ in new})
    Kc={c:C.logL(S(c)) for c in ctrl if os.path.exists(f'{H}/data/on/{c}.npz')}; rc=C.stats(sum(Kc.values())); pr('controls (my pipeline)',f"{len(Kc)} events: dtau {np.round(rc['t'],3)} Q {rc['Q']:.3f}"); ra=C.stats(sum(Kc.values())+sum(K.values())); pr('all together',f"{len(Kc)+9} events: dtau {np.round(ra['t'],3)} dfreq {np.round(ra['f'],3)} Q {ra['Q']:.3f}")
    np.savez(H+'/data/final.npz',x=x,X=X,lt=sum(K.values()),lc=sum(Kc.values())); 
json.dump(out,open(H+'/data/score.json','w'),indent=1)
