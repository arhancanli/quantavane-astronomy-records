"""Adds the later heavy mergers. python hq_sum.py power  (noise and planted echoes only: C2, C4, what the test can do) | open (reads sealed/)"""
import os,sys,json,glob,numpy as np
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; EV=json.load(open(D+'data/events.json')); LATER=[n for n in EV if n!='GW190521']; AG=np.linspace(0,2,81); PL=np.r_[0,.3,.45,.6,.8,1.07,1.4,2.0]; IA=int(np.argmin(abs(AG-.8))); NT=4000; TWO=['GW231123_135430','GW231028_153006']
def load(n,suf=''): z=np.load(f'{D}out/{n}_bg{suf}.npz'); return np.concatenate([z['L'][:,None],z['P']],1),z   # stretches x sizes x A
def toys(names,suf='',seed=0):
    T=0
    for i,n in enumerate(names): X,_=load(n,suf); T=T+X[np.random.default_rng(seed+100+list(EV).index(n)).integers(len(X),size=NT)]
    return T    # catalogues x planted sizes x A
def cls(T,t,q):     # limit on the common size at level q (0.1 or 0.05): T catalogues x sizes at A=0.8
    c=np.array([(T[:,k]<=t).mean() for k in range(T.shape[1])]); r=np.minimum.accumulate(c/max(c[0],1e-9)); i=np.nonzero(r<=q)[0]
    if not len(i): return np.inf
    i=i[0]; a,b=np.log(max(r[i-1],2e-4)),np.log(max(r[i],2e-4)); return PL[i-1]+(PL[i]-PL[i-1])*(a-np.log(q))/(a-b)
def best(L): return AG[L.argmax(-1)]
def power():
    for tag,names in (('all later heavy mergers',LATER),('GW231123 and GW231028',TWO),('without these two',[n for n in LATER if n not in TWO])):
        T=toys(names); U=toys(names,seed=5000); t=T[:,:,IA]; u=U[:,:,IA]; rho=np.sqrt(sum(float(np.load(f'{D}out/{n}_bg.npz')['rho'])**2 for n in names)); e90=np.array([cls(t,x,.1) for x in u[:600,0]]); e95=np.array([cls(t,x,.05) for x in u[:600,0]]); q=lambda v:'%.2f (%.2f-%.2f)'%tuple(np.percentile(np.minimum(v,2.),[50,16,84]))
        print('%s: %d events, loudness of a full first echo %.1f | if there is no echo: 90%% limit %s, 95%% limit %s, chance of 95%% limit below 1.07: %.3f, below 0.45: %.3f'%(tag,len(names),rho,q(e90),q(e95),np.mean(e95<1.07),np.mean(e95<.45)))
        for k in range(1,len(PL)): p=np.array([(t[:,0]>=x).mean() for x in u[:1500,k]]); b=best(U[:,k]); c90=np.mean([cls(t,x,.1)>=PL[k] for x in u[:500,k]]); c95=np.mean([cls(t,x,.05)>=PL[k] for x in u[:500,k]]); print('   planted %.2f: chance of noise median %.4f, below 0.001 in %.2f of cases; best common size %.2f (%.2f-%.2f); limits cover %.3f (90%%), %.3f (95%%)'%(PL[k],np.median(p),np.mean(p<.001),*np.percentile(b,[50,16,84]),c90,c95),flush=True)
    X,z=load('GW190521'); lB=np.log(np.exp(X-X.max(-1,keepdims=True)).mean(-1))+X.max(-1); 
    for k in range(len(PL)): s=lB[:,k]>=np.log(7.5); w=np.exp(X[:,k]-X[:,k].max(-1,keepdims=True)); c=np.cumsum(w,-1)/w.sum(-1,keepdims=True); m=np.array([np.interp(.5,x,AG) for x in c]); print('C4 GW190521-like, true size %.2f: Bayes factor above 7.5 in %.3f of %d; fitted size among these: %s; among all: %.2f'%(PL[k],s.mean(),len(s),'%.2f (%.2f-%.2f)'%tuple(np.percentile(m[s],[50,16,84])) if s.sum()>4 else 'too few',np.median(m)))
    print('RESULT power')
def opened():
    S={n:np.load(f'{D}sealed/{n}.npz') for n in EV}; print('event windows with a peak of 6 or more:',[(n,round(float(S[n]['peak']),1)) for n in EV if S[n]['peak']>=6]); R={}
    for tag,names in (('all later heavy mergers',LATER),('GW231123 and GW231028',TWO),('without these two',[n for n in LATER if n not in TWO])):
        t=toys(names)[:,:,IA]; L=sum(S[n]['L'] for n in names); o=L[IA]; w=np.exp(L-L.max()); c=np.cumsum(w)/w.sum(); r=dict(events=len(names),chance=float(np.mean(t[:,0]>=o)),limit90=float(cls(t,o,.1)),limit95=float(cls(t,o,.05)),best=float(best(L)),range90=[float(np.interp(x,c,AG)) for x in(.05,.5,.95)],lnB=float(np.log(w.mean())+L.max()),if_107=float(np.mean(t[:,5]<=o)),if_045=float(np.mean(t[:,2]<=o))); R[tag]=r; print(tag,{k:(np.round(v,4).tolist() if not isinstance(v,int) else v) for k,v in r.items()},flush=True)
    r=R['all later heavy mergers']; v='HOLDS' if r['chance']<.001 and .45<=r['best']<=1.64 else 'FALLS' if r['limit95']<.45 else 'FALLS AS FITTED' if r['limit95']<1.07 else 'CANNOT TELL'; print('OUTCOME by the frozen marks (an echo of the size fitted in GW190521, common to heavy mergers):',v)
    for n in EV:
        X,z=load(n); lB=np.log(np.exp(X[:,0]-X[:,0].max(-1,keepdims=True)).mean(-1))+X[:,0].max(-1); l=S[n]['L']; b=np.log(np.exp(l-l.max()).mean())+l.max(); w=np.exp(l-l.max()); c=np.cumsum(w)/w.sum(); R[n]=dict(B=float(np.exp(b)),chance=float(np.mean(lB>=b)),A=[float(np.interp(x,c,AG)) for x in(.05,.5,.95)],rho=float(S[n]['rho']),peak=float(S[n]['peak'])); print('%-18s full first echo %.1f | Bayes factor %.2f, chance of noise %.3f, A %.2f (%.2f-%.2f), peak %.1f'%(n,R[n]['rho'],R[n]['B'],R[n]['chance'],R[n]['A'][1],R[n]['A'][0],R[n]['A'][2],R[n]['peak']))
    R['outcome']=v; json.dump(R,open(D+'data/result_claim.json','w'),indent=1); print('RESULT opened')
if __name__=='__main__': (power if sys.argv[1]=='power' else opened)()
