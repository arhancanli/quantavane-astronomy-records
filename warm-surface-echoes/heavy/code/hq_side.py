"""Side numbers after the opening. python hq_side.py"""
import os,json,numpy as np
from importlib import util
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; s_=util.spec_from_file_location('hq_sum',D+'code/hq_sum.py'); S=util.module_from_spec(s_); s_.loader.exec_module(S); AG=S.AG; L_=S.LATER; IA=S.IA; Z={n:np.load(D+f'sealed/{n}.npz') for n in S.EV}
lme=lambda x,a=0:(lambda m:(m+np.log(np.mean(np.exp(x-m),a,keepdims=True))).squeeze(a))(x.max(a,keepdims=True)); rng=lambda l:(lambda c:[round(float(np.interp(p,c,AG)),2) for p in(.05,.5,.95)])(np.cumsum(np.exp(l-l.max()))/np.exp(l-l.max()).sum())
t=S.toys(L_)[:,:,IA]; o=sum(Z[n]['L'] for n in L_)
# 1 number of samples: the noise rows average 40 samples, the opening 400
r=np.random.default_rng(1); T=[]; 
for _ in range(300): T.append(sum(lme(Z[n]['LJA'][r.choice(len(Z[n]['LJA']),40,replace=False)].astype(float))[IA] for n in L_))
T=np.array(T); q=np.percentile(T,[5,50,95]); print('T of the data with 400 samples %.2f; with 40 random ones %.2f (90%%: %.2f to %.2f); 95%% limits for these: %.2f, %.2f, %.2f; chance of noise %.3f, %.3f, %.3f'%(o[IA],q[1],q[0],q[2],*[S.cls(t,x,.05) for x in q],*[np.mean(t[:,0]>=x) for x in q]))
# 2 leave one out, and the limit from subsets
m=[(round(float(S.cls(S.toys([k for k in L_ if k!=n])[:,:,IA],sum(Z[k]['L'][IA] for k in L_ if k!=n),.05)),2),n[:8]) for n in L_]; print('95% limit without one event: from',min(m),'to',max(m))
# 3 other reference sizes than 0.8
for a in (.45,.6,1.07,1.4): i=int(np.argmin(abs(AG-a))); u=S.toys(L_)[:,:,i]; print('reference size %.2f: 90%% limit %.2f, 95%% limit %.2f, chance of noise %.3f'%(a,S.cls(u,o[i],.1),S.cls(u,o[i],.05),np.mean(u[:,0]>=o[i])))
# 4 how GW190521 and the others go together
g=Z['GW190521']['L']; j=g+o; print('GW190521 alone: size',rng(g),'| the 15 others:',rng(o),'| together:',rng(j)); w=lambda l:np.exp(l-l.max())/np.exp(l-l.max()).sum(); lnR=np.log((np.exp(g-g.max())*np.exp(o-o.max())).mean())-np.log(np.exp(g-g.max()).mean())-np.log(np.exp(o-o.max()).mean()); print('odds for one common size against two free sizes (flat 0 to 2): %.2f to 1'%np.exp(lnR)); print('GW190521 at the size the others allow (0.52) against its own best: ln ratio %.2f; at zero: %.2f'%(np.interp(.52,AG,g)-g.max(),g[0]-g.max()))
# 5 Planck length held (no noise rows kept for it: Bayes only)
l0=sum(Z[n]['L0'] for n in L_); print('Planck length held, 15 events: size',rng(l0),'Bayes factor for an echo %.2f'%np.exp(lme(l0))); print('distance free: Bayes factor for a common echo %.3f'%np.exp(lme(o)))
# 6 chances of noise of the 15 single events
from scipy.stats import kstest
p=[]; 
for n in L_: X,_=S.load(n); b=lme(X[:,0].astype(float),1); p.append(np.mean(b>=lme(Z[n]['L'])))
print('15 single chances of noise: lowest %.3f, median %.2f, KS against flat %.2f'%(min(p),np.median(p),kstest(p,'uniform')[1])); print('RESULT side')
