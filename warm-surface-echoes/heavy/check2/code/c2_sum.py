# referee: stack of the 15 with the referee's own program (own rows data/own_*.npz)
import numpy as np,json,glob,os
EV=[n for n in json.load(open('../data/events.json')) if n!='GW190521' and os.path.exists(f'data/own_{n}.npz')]; AG=np.linspace(0,2,81); PL=np.r_[0,.3,.45,.6,.8,1.07]; rg=np.random.default_rng(3); Z={n:np.load(f'data/own_{n}.npz') for n in EV}
def go(names):
    T=0; U=0; t=0; l=0
    for n in names: X=Z[n]['noise']; T=T+X[:,rg.integers(X.shape[1],size=200000)]; U=U+X[:,rg.integers(X.shape[1],size=1500)]; t+=Z[n]['on'][32]; l=l+Z[n]['on']
    def lim(t,q=.05):
        c=(T<=t).mean(1); r=np.minimum.accumulate(c/max(c[0],1e-9)); i=np.nonzero(r<=q)[0]
        if not len(i): return 9.
        i=i[0]; return PL[i-1]+(PL[i]-PL[i-1])*(np.log(r[i-1])-np.log(q))/(np.log(r[i-1])-np.log(max(r[i],1e-7)))
    w=np.exp(l-l.max()); c=np.cumsum(w)/w.sum(); e=np.percentile([lim(x) for x in U[0,:400]],[50,16,84]); cov=[np.mean([lim(x)>=PL[k] for x in U[k,:300]]) for k in (2,3,4)]
    return 'chance of noise %.3f | CLs 90/95: %.2f/%.2f, expected 95: %.2f (%.2f-%.2f) | Bayes 90/95: %.2f/%.2f, Bayes factor %.2f | P(as empty | 1.07) %.1e, at 0.45 %.3f | cover at .45 .6 .8: %s'%((T[0]>=t).mean(),lim(t,.1),lim(t),*e,np.interp(.9,c,AG),np.interp(.95,c,AG),w.mean()*np.exp(l.max()),(T[5]<=t).mean(),(T[2]<=t).mean(),np.round(cov,2)),l
r,l=go(EV); print(len(EV),'events, own program:',r)
if len(EV)>2: print('GW231123+GW231028:',go(EV[:2])[0]); print('others:',go(EV[2:])[0]); print('without GW231123:',go(EV[1:])[0])
q=[np.mean(Z[n]['noise'][0]>=Z[n]['on'][32]) for n in EV]; print('single chances of noise: lowest %.3f (%s), median %.2f'%(min(q),EV[int(np.argmin(q))],np.median(q)))
fr=np.linspace(0,1,201)
for A in (.6,.8,1.07): L=np.array([np.exp(np.interp(A,AG,Z[n]['on'])) for n in EV]); r=np.log(1-fr[:,None]+fr[:,None]*L).sum(1); w=np.exp(r-r.max()); c=np.cumsum(w)/w.sum(); print('share of heavy mergers that may carry an echo of %.2f (others none), 95 per cent, flat prior: below %.2f'%(A,np.interp(.95,c,fr)))
for g in sorted(glob.glob('data/own_GW190521*.npz')): z=np.load(g); o=z['on']; w=np.exp(o-o.max()); c=np.cumsum(w)/w.sum(); print(g[9:-4],'Bayes factor %.2f, at Planck %.2f, size %.2f (%.2f-%.2f), chance of noise %.3f'%(w.mean()*np.exp(o.max()),np.exp(z['on0']-z['on0'].max()).mean()*np.exp(z['on0'].max()),*[np.interp(v,c,AG) for v in (.5,.05,.95)],np.mean(z['noise'][0]>=o[32])),'| together with the others: 90/95 per cent Bayes %.2f/%.2f'%tuple(np.interp((.9,.95),*(lambda s:(np.cumsum(np.exp(s-s.max()))/np.exp(s-s.max()).sum(),AG))(o+l))))
np.savez('data/own_stack.npz',l=l,AG=AG)
