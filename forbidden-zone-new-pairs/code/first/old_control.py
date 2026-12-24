# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
import sys; from gapcore import *
print('VT fit: found',NFOUND,'rms pull %.2f'%CHI,'coef',np.round(CO,2)); print('VT(45,45)/VT(60,30)/VT(80,40)/VT(100,100)',np.round(exp([lvt(np.array(a*1.),np.array(b*1.)) for a,b in((45,45),(60,30),(80,40),(100,100))]),2))
rng=np.random.default_rng(11); T=table(OLD); print('old events',len(T)); S=[e for e in T if e['m1'][0]>=CMIN]; D=[e for e in S if e['m1'][0]>=EDGE]; print('m1>=28:',len(S),'m1>=44:',len(D))
ZG=[];ZN=[];K=[];C=[];B=[];SG=[];P44=[];LE=[]; mg=np.arange(28,95,1.); 
k=sum(np.mean(e['m1'][0]+(e['m1'][1]+e['m1'][2])/2/1.645*rng.normal(size=4000)>GL) for e in S); ze=rng.beta(k+1,len(S)-k+1,NL); print('share above edge among old m1>=28: %.2f'%(k/len(S))); None
# edge recovered from old events alone: flat prior on the lower edge, beta from the no-gap fit, upper edge fixed at the claim's median
bb=N['beta'][:60]; T2=np.stack([Btab(bb,np.full(60,a),np.full(60,GH)) for a in mg]); LL=np.zeros((len(mg),60))
for e in S:
    er=errs(e); m1,m2,c,w=pseudo(log(e['m1'][0]),log(e['m2'][0]),e['chi'][0],er,2000,rng)
    q=(m1>15)&(m2<=m1)&(m2>3)&(m1<299); a1,a2,ww=m1[q],m2[q],w[q]; i,r=ip(a1); h=ww*np.interp(a1,M1,H1); pw=exp(bb[:,None]*log(a2)[None])
    for j,a in enumerate(mg):
        x=pw/(T2[j][:,i]*(1-r)+T2[j][:,i+1]*r)*h; LL[j]+=log((x*((a2<a)|(a2>GH))).sum(1)+.5*x.mean(1))
    if e in D: zg,zn,pg,pa=zvec(m1,m2,w); ZG.append(zg);ZN.append(zn);K.append(pg); LE.append((e['name'],round(e['m1'][0]),round(e['m2'][0]),round(pg,2),round(float(log(zg.mean()/zn.mean())),2)))
    if np.isfinite(e['chi'][0]): cl,bl,g1,u=spinvec(m1,m2,c,w,ze); C.append(cl);B.append(bl);SG.append(g1)
p=exp(LL-LL.max()).mean(1); p/=p.sum(); cdf=np.cumsum(p); print('T1a edge from old events, flat prior: median %.0f, 90%% %.0f to %.0f'%tuple(np.interp([.5,.05,.95],cdf,mg)))
print('T1b ln odds gap/no gap old D: joint %.2f ess %.0f %.0f, event by event %.2f; K=%.2f n50=%d of %d'%(*oddsA(np.array(ZG),np.array(ZN)),sum(K),sum(np.array(K)>.5),len(K)))
print('T1c ln odds spin change/mass-blind, old m1>=28: joint %.2f ess %.0f %.0f, by event %.2f; against one Gaussian %.2f'%(*oddsA(np.array(C),np.array(B)),oddsA(np.array(C),np.array(SG))[0]))
print(sorted(LE,key=lambda x:-x[3])[:8])
