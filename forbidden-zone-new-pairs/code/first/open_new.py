# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# opens the new events; everything named in RULE.md. python open_new.py
import sys,os; from gapcore import *
rng=np.random.default_rng(21); T=table(NEW); S=[e for e in T if e['m1'][0]>=CMIN]; D=[e for e in S if e['m1'][0]>=EDGE]; k0,n0=json.load(open(D_+'zeta_old.json')); ze=np.random.default_rng(5).beta(k0+1,n0-k0+1,NL)
def get(e):
    p=W_+f"pe/{e['name']}.npz"
    if os.path.exists(p):
        a=np.load(p); m1,m2,z,c=a['m1'].astype(float),a['m2'].astype(float),a['z'].astype(float),a['chi'].astype(float); return np.maximum(m1,m2),np.minimum(m1,m2),c,(1+z)**1.1,str(a['wf'])[4:14]   # population/prior in z: (1+z)^(lam-2), lam=3.1; masses flat in detector frame
    x=pseudo(log(e['m1'][0]),log(e['m2'][0]),e['chi'][0],errs(e),3000,rng); return *x,'TABLE'
cat=[];ZG=[];ZN=[];K=[];CL=[];BL=[];SG=[];SM=[];row=[]
for e in S:
    m1,m2,c,w,wf=get(e); d=e in D; c=np.where(np.isfinite(c),c,0.); r=[e['name'],e['cat'][-3:],e['far'],round(float(np.median(m1)),1),*np.round(np.percentile(m2,[5,50,95]),1),*np.round(np.percentile(c,[5,50,95]),2),wf]; cl,bl,g1,u=whole(lambda *x:spinvec(*x,ze),m1,m2,c,w); CL.append(cl);BL.append(bl);SG.append(g1); r+=[round(float(log(cl.mean()/bl.mean())),2)]
    if d: zg,zn,pg,pa=whole(zvec,m1,m2,w); ZG.append(zg);ZN.append(zn);K.append(pg); r+=[round(pg,3),round(float(log(zg.mean()/zn.mean())),2)]
    row.append(r); s=rng.integers(len(m1),size=1500); SM.append((m1[s],m2[s],w[s]))
ZG,ZN,K,CL,BL,SG=map(np.array,(ZG,ZN,K,CL,BL,SG)); iD=np.array([e in D for e in S]); cD=np.array([e['cat'][-3:] for e in D]); cS=np.array([e['cat'][-3:] for e in S]); fD=np.array([e['far'] for e in D]); fS=np.array([e['far'] for e in S])
fa=lambda a:'%.2f (ess %.0f/%.0f, by event %.2f)'%a
print('new events',len(T),'m1>=28',len(S),'m1>=44',len(D),'from samples',sum(r[10]!='TABLE' for r in row)); print('RESULT A',fa(oddsA(ZG,ZN)),'n50',int((K>.5).sum()),'n90',int((K>.9).sum()),'K %.1f'%K.sum()); print('RESULT B',fa(oddsA(CL,BL)),'against one bell %.2f'%oddsA(CL,SG)[0])
for c in ('5.0','6.0'): print(' catalogue',c,'nD',(cD==c).sum(),'A',fa(oddsA(ZG[cD==c],ZN[cD==c])),'n50',int((K[cD==c]>.5).sum()),'| nS',(cS==c).sum(),'B',fa(oddsA(CL[cS==c],BL[cS==c])))
q=fD<=.25; print(' far<=.25: nD',q.sum(),'A',fa(oddsA(ZG[q],ZN[q])),'B',fa(oddsA(CL[fS<=.25],BL[fS<=.25])))
v=log(ZG.mean(1)/ZN.mean(1)); j=np.argmax(abs(v)); q=np.arange(len(D))!=j; print(' without',D[j]['name'],'A',fa(oddsA(ZG[q],ZN[q])),'n50',int((K[q]>.5).sum())); v2=log(CL.mean(1)/BL.mean(1)); j2=np.argmax(abs(v2)); q=np.arange(len(S))!=j2; print(' without',S[j2]['name'],'B',fa(oddsA(CL[q],BL[q])),'| B heavy only',fa(oddsA(CL[iD],BL[iD])),'B 28-44 only',fa(oddsA(CL[~iD],BL[~iD])))
L=[e for e in T if 15<=e['m1'][0]<CMIN and np.isfinite(e['chi'][0])]; X=[spinvec(*pseudo(log(e['m1'][0]),log(e['m2'][0]),e['chi'][0],errs(e),2000,rng),ze)[:2] for e in L]; print(' events of 15 to 28 suns:',len(L),'their B',fa(oddsA(np.array([x[0] for x in X]),np.array([x[1] for x in X]))) if L else '')
mg=np.arange(28,95,1.); bb=N['beta'][:60]; T2=np.stack([Btab(bb,np.full(60,a),np.full(60,GH)) for a in mg]); LL=np.zeros((len(mg),60)); ph=np.arange(0,2.01,.05); Ph=np.zeros((len(ph),60)); BB=Btab(bb); Bo=Btab(bb,np.full(60,GL),np.full(60,GH))
for (m1,m2,w),d in zip(SM,iD):
    k=(m1>15)&(m2>3)&(m1<299)&(m2<=m1); m1,m2,w=m1[k],m2[k],w[k]; i,r=ip(m1); h=w*np.interp(m1,M1,H1); pw=exp(bb[:,None]*log(m2)[None]); at=lambda B:B[:,i]*(1-r)+B[:,i+1]*r
    for j,a in enumerate(mg): x=pw/at(T2[j])*h; LL[j]+=log((x*((m2<a)|(m2>GH))).sum(1)+.5*x.mean(1))
    if d:
        o,b=at(Bo),at(BB); ing=(m2>GL)&(m2<GH)
        for j,f in enumerate(ph): Ph[j]+=log((pw*h*np.where(ing,f,1.)/(o+f*(b-o))).sum(1)+1e-300)
def post(L,g): p=exp(L-L.max()).mean(1); p/=p.sum(); return np.interp([.5,.05,.95],np.cumsum(p),g),g[np.argmax(p)],p
print(' edge from new events alone, flat prior: median %.0f (%.0f to %.0f), peak %.0f'%(*post(LL,mg)[0],post(LL,mg)[1])); a=post(Ph,ph); print(' filling of the zone 44 to 113 (0 empty, 1 no zone): median %.2f (%.2f to %.2f), peak %.2f, p(0)/p(1) %.2g'%(*a[0],a[1],a[2][0]/a[2][20]))
only=sum(float(np.mean((x[0]>GL)&(x[0]<GH)&(x[1]<GL))) for x in SM); print(' heavier inside, lighter below: %.1f of %d (claim: 53 +25 -20 per 300)'%(only,len(T)))
json.dump(row,open(D_+'first_rows.json','w')); np.savez(S_+'first_Z.npz',ZG=ZG,ZN=ZN,K=K,CL=CL,BL=BL,iD=iD,edge=post(LL,mg)[2],mg=mg,phi=a[2],ph=ph); print(' heavy events by lighter mass:'); [print('  ',*r) for r in sorted([r for r in row if len(r)>12],key=lambda r:-r[12])[:14]]
