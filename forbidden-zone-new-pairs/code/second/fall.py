# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# attacks 3 and 4: rival models that fall smoothly, fitted here to the OLD events (importance weights on the claim authors' own no-gap draws), then scored on the new
import sys; from pop import *
ND=int(sys.argv[1]); rng=np.random.default_rng(2); T0=1396417050; xx=lambda x:(x[0],x[1],x[2])
To=events(OLDC); Xo=[samples(n,p,rng,1200) for n,p,c in To]; print('old',len(To),'PE',sum(x[4]=='PE' for x in Xo)); Do=Dat([xx(x) for x in Xo]); Io=Inj(0,T0); print('O4a injections',Io.n)
# control: my old likelihood against the released log_likelihood
for n in ('nogap','gap'):
    kd,d=load(n,250); J,_,_=score(kd,d,range(250),Do,Io); print('control',n,'corr with released lnL %.2f'%np.corrcoef(J,d['log_likelihood'])[0,1],'slope %.2f'%np.polyfit(d['log_likelihood'],J,1)[0],'spread mine %.1f released %.1f'%(J.std(),d['log_likelihood'].std()),flush=True)
Tn=events(NEWC); Xn=[samples(n,p,rng) for n,p,c in Tn]; tm=np.array([p['mass_1_source']['best'] for n,p,c in Tn]); Ia=Inj(T0,9e9); Ic=Inj(T0,9e9,cut=28.); D28=Dat([xx(x) for x,t in zip(Xn,tm) if t>=28]); D44=Dat([xx(x) for x,t in zip(Xn,tm) if t>=44]); C=Cond(Ia)
kd,d=load('nogap',40); h=np.mean([ (lambda L:np.interp(C.g1,GR,L[0]/np.maximum(normtab(L[1],L[2]),1e-30))*C.nt(L[1],L[2]))(laws(kd,d,k)) for k in range(40)],0)
def run(base,name,extra):
    kd,d=load(base,ND,seed=11); K=range(ND); b,_,_=score(kd,d,K,Do,Io); e={**d,**extra(ND)}; o,_,_=score(kd,e,K,Do,Io); w=o-b; n28,_,_=score(kd,e,K,D28,Ic); nC,_=scoreC(kd,e,K,D44,C,h); W=np.exp(w-w.max()); ps=lambda k:'%s %.1f (%.1f to %.1f)'%(k,*[np.interp(q,np.cumsum(W[np.argsort(e[k])])/W.sum(),np.sort(e[k])) for q in(.5,.05,.95)])
    f=lambda L:float((w+L).max()+np.log(np.exp(w+L-(w+L).max()).sum())-w.max()-np.log(W.sum())); print('%-22s on %-10s old lnBF over base %.2f (ess %.0f) | %s | new m1>=28 %.2f | new cond %.2f (ess %.0f)'%(name,base,lme(w),ess(w),', '.join(ps(k) for k in extra(3)),f(n28),f(nC),ess(w+nC)),flush=True); return f(n28),f(nC)
r=np.random.default_rng(5); print('scores of base no gap for comparison:'); zero=run('nogap','no gap',lambda n:dict(fall_m=np.full(n,1e6),fall_s=np.full(n,2.)))
S={}
S['fall']=run('nogap','smooth fall',lambda n:dict(fall_m=np.random.default_rng(6).uniform(20,90,n),fall_s=np.random.default_rng(7).uniform(1,30,n)))
S['fall broken']=run('LVK_broken','smooth fall',lambda n:dict(fall_m=np.random.default_rng(6).uniform(20,90,n),fall_s=np.random.default_rng(7).uniform(1,30,n)))
S['zone']=run('nogap','zone (own weights)',lambda n:dict(gap_low=np.random.default_rng(8).uniform(30,75,n),gap_width=np.random.default_rng(9).uniform(20,120,n)))
print('RESULT against no gap:',{k:(round(v[0]-zero[0],2),round(v[1]-zero[1],2)) for k,v in S.items()})
