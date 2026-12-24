import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import tcrb_score as S, numpy as np
R=[x for x in S.rows() if x['tier']=='P' and x['sort']=='E']; w=S.weights(R); cl=[x['cluster'] for x in R]; lim=np.array([not x['actual'] for x in R]); rng=np.random.default_rng(8)
def ks(share,n=20000):
    out=[]; f1=[]
    for _ in range(n):
        c={k:rng.normal() for k in set(cl)}; z=np.abs(np.sqrt(share)*np.array([c[k] for k in cl])+np.sqrt(1-share)*rng.normal(size=len(R))); out.append(S.Kstat(z,w)); f1.append((w*(z<=1)).sum()/w.sum())
    return np.array(out),np.array(f1)
for sh in (0,.5,1): k,f=ks(sh); print('honest forecasters, shared part %.1f: chance of K at least 2.63: %.4f; of 40 percent or less inside one sigma: %.4f'%(sh,np.mean(k>=2.63),np.mean(f<=.401)))
F=[x for x in R if x['actual']]; z=np.array([S.zof(x)[0] for x in F]); wf=S.weights(F); q=S.boot(F,z,S.Kstat); print('finished cases only (added later): forecasts',len(F),'clusters',len({x['cluster'] for x in F}),'K %.2f 95%% %.2f to %.2f, inside 1 sigma %.2f, 2 sigma %.2f'%(S.Kstat(z,wf),q[0],q[4],(wf*(z<=1)).sum()/wf.sum(),(wf*(z<=2)).sum()/wf.sum()))
T=[x for x in S.rows() if x['star']=='T CrB' and x['tier']=='P']
