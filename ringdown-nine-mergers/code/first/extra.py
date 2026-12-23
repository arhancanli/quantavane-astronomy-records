import sys; sys.path.insert(0,__file__.rsplit('/',1)[0])
import json,os,numpy as np,combine as C
T=json.load(open(C.H+'/data/targets.json')); S=lambda n: np.load(f'{C.H}/data/on/{n}.npz')['s']; Z=np.load(C.H+'/data/lvk/kde.npz'); new=[d['name'] for d in T if d['group']=='o4c' and d['pass']]; ctrl=[d['name'] for d in T if d['group']=='ctrl' and os.path.exists(f"{C.H}/data/on/{d['name']}.npz")]
nm=lambda c: c if c in Z.files else [k for k in Z.files if k.startswith(c[:8])][0]
def p(t,L): r=C.stats(L); print('%-58s dtau %+.3f [%.3f,%.3f] dfreq %+.3f Q2D %.3f'%(t,r['t'][1],r['t'][0],r['t'][2],r['f'][1],r['Q'])); return r['t'][1]
K9=sum(C.logL(S(n)) for n in new); Kc=sum(C.logL(S(c)) for c in ctrl); p('same 14 controls, LVK posteriors',sum(Z[nm(c)] for c in ctrl)); p('same 14 controls, my pipeline',Kc); p('nine O4c, my pipeline',K9)
A=[n for n in Z.files if n not in('GW191109_010717','GW200208_130117')]; L31=sum(Z[n] for n in A); p('LVK 31 events',L31); p('LVK 31 + my nine O4c (uncorrected)',L31+K9)
t=C.TX; u=np.where(t>-.02,.17,.15)/1.645; g=-.5*((t+.02)/u)**2; f=-.5*((C.FX-.01)/(.03/1.645))**2; G=f[:,None]+g[None,:]; p('nine O4c + published GW250207 (LVK)',K9+G); p('LVK 31 + nine O4c + GW250207',L31+K9+G)
for tag in('gr','grm','grc'):
    o=C.inj(tag)
    if len(o)<9: continue
    x,ff,Q=C.pseudo(o,1000); K={e:[C.cached(v) for v in w] for e,w in o.items()}; r=np.random.default_rng(3); q=[]
    for _ in range(1000): pp=sum(K[e][r.integers(len(K[e]))] for e in K); pp=np.exp(pp-pp.max()).sum(0); q.append(pp[t<0].sum()/pp.sum())
    q=np.array(q); m=np.array([np.median(np.load(v)['s'][:,5]) for w in o.values() for v in w]); print(tag,'events',len(o),'inj',len(m),'b %+.3f s %.3f'%(x.mean(),x.std()),'mean single median %+.3f'%m.mean(),'| P(dtau<0)<1%%: %.3f of relativity catalogues, <2.5%%: %.3f, <5%%: %.3f'%((q<.01).mean(),(q<.025).mean(),(q<.05).mean()))
