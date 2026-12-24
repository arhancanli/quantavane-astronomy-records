# referee: how firm is the limit 0.52? lane's saved noise rows and event rows, own summing: more artificial catalogues, bootstrap of the 160 stretches, reference sizes, own CLs, Bayes, weight of events
import numpy as np,json
D='../'; EV=[n for n in json.load(open(D+'data/events.json')) if n!='GW190521']; AG=np.linspace(0,2,81); PL=np.r_[0,.3,.45,.6,.8,1.07,1.4,2.]; rg=np.random.default_rng(77)
B={}; O={}
for n in EV: z=np.load(D+f'out/{n}_bg.npz'); B[n]=np.concatenate([z['L'][:,None],z['P']],1).astype(float); O[n]=np.load(D+f'sealed/{n}.npz')['L']
def toys(names,ia,N,boot=False):
    T=np.zeros((N,len(PL)))
    for n in names:
        X=B[n][:,:,ia]
        if boot: X=X[rg.integers(len(X),size=len(X))]
        T+=X[rg.integers(len(X),size=N)]
    return T
def lim(T,t,q):
    c=(T<=t).mean(0); r=c/max(c[0],1e-9); r=np.minimum.accumulate(r); i=np.nonzero(r<=q)[0]
    if not len(i): return np.inf
    i=i[0]; lo=max(r[i],1e-7); return PL[i-1]+(PL[i]-PL[i-1])*(np.log(r[i-1])-np.log(q))/(np.log(r[i-1])-np.log(lo))
i8=int(np.argmin(abs(AG-.8)))
def rep(tag,names):
    o=sum(O[n] for n in names); T=toys(names,i8,200000); e=np.array([lim(T,x,.05) for x in toys(names,i8,400)[:,0]]); b=np.array([lim(toys(names,i8,20000,True),o[i8],.05) for _ in range(60)]); w=np.exp(o-o.max()); c=np.cumsum(w)/w.sum()
    print('%-22s 200000 catalogues: chance of noise %.3f, limits 90/95: %.2f/%.2f, expected 95%%: %.2f (%.2f-%.2f); redrawn noise stretches: 95%% limit %.2f (%.2f-%.2f); Bayes 90/95%%: %.2f/%.2f; P(as empty | 1.07) %.1e'%(tag,(T[:,0]>=o[i8]).mean(),lim(T,o[i8],.1),lim(T,o[i8],.05),*np.percentile(e,[50,16,84]),*np.percentile(b,[50,5,95]),np.interp(.9,c,AG),np.interp(.95,c,AG),(T[:,5]<=o[i8]).mean()),flush=True)
rep('all 15',EV); two=EV[:2]; rep('two loudest',two); rep('other 13',EV[2:])
# many catalogues, other reference sizes, and the statistic the claimant would use: Bayes factor flat 0-2 and maximum
o=sum(O.values())
for a in (.3,.45,.6,.8,1.07,1.4): i=int(np.argmin(abs(AG-a))); T=toys(EV,i,200000); e=np.median([lim(T,x,.05) for x in toys(EV,i,300)[:,0]]); print('reference size %.2f: 90/95%% limit %.2f/%.2f, expected 95%% %.2f, chance of noise %.3f'%(a,lim(T,o[i],.1),lim(T,o[i],.05),e,(T[:,0]>=o[i]).mean()))
N=20000; F=np.zeros((N,len(PL),81))
for n in EV: F+=B[n][rg.integers(len(B[n]),size=N)]
m=F.max(-1); lb=m+np.log(np.exp(F-m[...,None]).mean(-1)); om=o.max(); ol=om+np.log(np.exp(o-om).mean())
print('statistic = Bayes factor flat 0-2: %.3f, chance of noise %.3f, 90/95%% limit %.2f/%.2f, expected 95%% %.2f'%(np.exp(ol),(lb[:,0]>=ol).mean(),lim(lb,ol,.1),lim(lb,ol,.05),np.median([lim(lb,x,.05) for x in lb[:300,0]])))
s=np.array([np.load(D+f'sealed/{n}.npz')['rho'] for n in EV],float); f=[np.mean((B[n][:,4,i8]-B[n][:,0,i8].mean())) for n in EV]; f=np.array(f)
print('share of the mean separation of 0.8 from noise:',{n[:8]:round(float(x),2) for n,x in zip(EV,f/f.sum())}); print('spread among events needed? ln L at 1.07 per event:',{n[:8]:round(float(np.interp(1.07,AG,O[n])),1) for n in EV})
# sizes that differ from merger to merger: exponential population with mean mu
G=lambda mu:np.exp(-AG/mu)/np.exp(-AG/mu).sum(); mus=np.linspace(.02,2,100); lp=np.array([sum(np.log((np.exp(O[n]-O[n].max())*G(m)).sum())+O[n].max() for n in EV) for m in mus]); w=np.exp(lp-lp.max()); c=np.cumsum(w)/w.sum(); print('sizes drawn from an exponential with mean mu (flat prior 0-2): mu 95%% below %.2f; ln evidence at mu=1.07 against no echo %.1f'%(np.interp(.95,c,mus),np.interp(1.07,mus,lp)))
fr=np.linspace(0,1,101); r=np.array([sum(np.log(1-x+x*np.exp(np.interp(1.07,AG,O[n]))) for n in EV) for x in fr]); w=np.exp(r-r.max()); c=np.cumsum(w)/w.sum(); print('share of heavy mergers with an echo of 1.07: 95%% below %.2f (Bayes, flat)'%np.interp(.95,c,fr))
