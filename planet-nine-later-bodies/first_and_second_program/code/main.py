"""python -I code/main.py sim | real      (run from the lane folder)"""
exec(open('code/core.py').read()); import time; t0=time.time(); MODE=sys.argv[1]; J21=Time('2021-08-20').jd; Lg=np.log(10)
def setup(old,new,seed,bf=J21,main=dict(),nth=2000,near=False,rmin=30.):
    rng=np.random.default_rng(seed); P,ev,L=posterior([BY[n] for n in old],[cloud(BY[n],finds(before=bf,excl=n),rng,n=20000,**main) for n in old]); th=draw(P,nth,rng); C=[]
    for n in new:
        o=BY[n]; c=cloud(o,finds(excl=n,near=o['jd'] if near else None,rmin=rmin),rng,n=4000,**main); s=np.sin(o['el'][2])/np.sin(SIG)
        F=lf(th,c[0],c[1],s).astype(np.float32); C.append(dict(n=n,v=c[0],O=c[1],s=s,F=F,norm=np.log(np.exp(F[:,0]).mean(0))))   # F: cloud x 4 options x theta
    return P,ev,L,th,C,rng
def score(f4,norm):  # f4: (..,4,theta) log density of the four options, column 0 the real one -> log BF1 terms, log BF2 terms per theta
    m=f4.max(-2); return f4[...,0,:]-(np.log(np.exp(f4-m[...,None,:]).mean(-2))+m), f4[...,0,:]-norm
def summary(P,ev,L,old):
    a=P.sum(1).reshape(len(GM),len(GK)); b=P.sum(0).reshape(len(GM),len(GK)); i=np.unravel_index(a.argmax(),a.shape); j=np.unravel_index(b.argmax(),b.shape)
    return 'H1 from old: varpi peak %d deg k %.2f (mean k %.2f) | node peak %d deg kp %.2f (mean %.2f) | evidence old, log10 BF %.2f'%(np.degrees(GM[i[0]]),GK[i[1]],(a.sum(0)*GK).sum(),np.degrees(GM[j[0]]),GK[j[1]],(b.sum(0)*GK).sum(),ev/Lg)
def world(C,th,rng,T,rep,planet):
    """T artificial samples, each rep times the bodies of C; planet: angles drawn with a theta of the posterior, else by discovery alone"""
    A=np.zeros((T,th.shape[0]),np.float32);B=A.copy(); q=rng.integers(0,len(th),T)
    for c in C:
        N=len(c['v']); W=np.exp(c['F'][:,0]) if planet else None; cs=np.cumsum(W,0) if planet else None
        s1,s2=score(c['F'],c['norm'])
        for _ in range(rep):
            j=np.array([np.searchsorted(cs[:,k],rng.random()*cs[-1,k]) for k in q]).clip(0,N-1) if planet else rng.integers(0,N,T); A+=s1[j]; B+=s2[j]
    return lme(A)/Lg,lme(B)/Lg
if MODE=='sim':
    P,ev,L,th,C,rng=setup(OLD,NEW,1); print(summary(P,ev,L,OLD)); np.savez('data/theta.npz',th=th)
    n0=world(C,th,rng,8000,1,False); print('K4 no planet: mean BF1 %.3f BF2 %.3f (must be 1)'%tuple((10**x).mean() for x in n0),'+-',[round(float((10**x).std()/80),3) for x in n0])
    h=world(C,th,rng,8000,1,False)
    for lab,x,y in (('BF1',n0[0],h[0]),('BF2',n0[1],h[1])): r=np.searchsorted(np.sort(x),y,side='right')/len(x); print('K4',lab,'5 percent level hit',round(float((r>.95).mean()),4),'low side',round(float((r<.05).mean()),4))
    print('sec %.0f'%(time.time()-t0),flush=True)
    for rep in (1,2,4,8,16):
        T=2000 if rep<5 else 700; a=world(C,th,rng,T,rep,False); b=world(C,th,rng,T,rep,True); g=[(x[0]+x[1])/2 for x in (a,b)]
        for lab,x,y in (('BF1',a[0],b[0]),('BF2',a[1],b[1])):
            print('N=%d %s'%(8*rep,lab),'planet: >10 %.2f >100 %.2f <1/10 %.2f median %.2f |'%((y>1).mean(),(y>2).mean(),(y<-1).mean(),np.median(y)),'none: <1/10 %.2f <1/100 %.2f >10 %.3f median %.2f'%((x<-1).mean(),(x<-2).mean(),(x>1).mean(),np.median(x)),'sec %.0f'%(time.time()-t0),flush=True)
        if rep==1: np.savez('data/power8.npz',n1=a[0],n2=a[1],p1=b[0],p2=b[1])
def evalreal(names,th,C,use=None):
    A=[];B=[]
    for c in C:
        o=BY[c['n']]; v,O=real(o); s1,s2=score(lf(th,v,O,c['s'])[None],c['norm']); A.append(s1[0]);B.append(s2[0])
    return np.array(A),np.array(B)
def allfour(names,th,C):
    X=[]
    for c in C:
        o=BY[c['n']]; v,O=real(o); X.append(np.array([score(lf(th,np.roll(v,-k),np.roll(O,-k),c['s'])[None],c['norm'])[0][0] for k in range(4)]))
    return X
if MODE=='real':
    import itertools
    def report(lab,old,new,seed=11,**kw):
        P,ev,L,th,C,rng=setup(old,new,seed,**kw); A,B=evalreal(new,th,C); print('%-34s N=%d BF1 %.4g BF2 %.4g'%(lab,len(new),10**(lme(A.sum(0))/Lg),10**(lme(B.sum(0))/Lg)),flush=True); return P,ev,L,th,C,rng,A,B
    P,ev,L,th,C,rng,A,B=report('MAIN',OLD,NEW); print(summary(P,ev,L,OLD))
    X=allfour(NEW,th,C); real1=lme(A.sum(0)); tot=np.array([lme(sum(x[k] for x,k in zip(X,c))) for c in itertools.product(range(4),repeat=len(X))]); print('p1 exact: chance of BF1 as large %.4f, as small %.4f (of %d)'%((tot>=real1-1e-9).mean(),(tot<=real1+1e-9).mean(),len(tot)))
    n=world(C,th,rng,20000,1,False); b=world(C,th,rng,4000,1,True); r2=lme(B.sum(0))/Lg; r1=real1/Lg
    print('place of the real BF2 among artificial samples: no planet, as large %.4f as small %.4f | with planet, as small %.4f ; BF1 with planet as small %.4f'%((n[1]>=r2).mean(),(n[1]<=r2).mean(),(b[1]<=r2).mean(),(b[0]<=r1).mean()))
    print('object      varpi  node  incl  |  away from 60 | log10 BF1, BF2 alone | main without it BF1 BF2')
    for i,nm in enumerate(NEW):
        v,O=real(BY[nm]); k=[j for j in range(len(NEW)) if j!=i]; print('%-11s %5.0f %5.0f %5.1f | %4.0f | %6.2f %6.2f | %.3g %.3g'%(nm,np.degrees(v[0]),np.degrees(O[0]),np.degrees(BY[nm]['el'][2]),abs(np.degrees(np.angle(np.exp(1j*(v[0]-D2(60.)))))),lme(A[i])/Lg,lme(B[i])/Lg,10**(lme(A[k].sum(0))/Lg),10**(lme(B[k].sum(0))/Lg)))
    report('V1 flat in true anomaly',OLD,NEW,main=dict(flat=True)); report('V2 divided by latitude density',OLD,NEW,main=dict(dens=True)); report('V3 finds beyond 50 au',OLD,NEW,rmin=50.); report('V4 finds within 1.5 years',OLD,NEW,near=True); report('V5 with 2014 WB556',OLD,NEW+['2014 WB556'])
    report('V6 designated after 20 Aug 2021',OLD,NEW[4:]); report('V7 a below 600',OLD,[x for x in NEW if BY[x]['el'][0]<600])
    for lab,col in (('V8 perihelion alone',3),('V9 pole alone',1)):
        t=th.copy(); t[:,col]=0; CC=[]
        for c in C: F=lf(t,c['v'],c['O'],c['s']); CC.append(dict(c,norm=np.log(np.exp(F[:,0]).mean(0))))
        a,bb=evalreal(NEW,t,CC); print('%-34s BF1 %.4g BF2 %.4g'%(lab,10**(lme(a.sum(0))/Lg),10**(lme(bb.sum(0))/Lg)))
    # published procedure on old, new, both; and p2
    def pub(names,bf,nmc=200000):
        ob=[];sim=np.zeros((nmc,4))
        for x in names:
            o=BY[x]; v,O=real(o); e=o['el'][1]; ob.append(xypq(e,o['el'][2],v[0],O[0])); c=cloud(o,finds(before=bf,excl=x),rng,n=20000,fixi=False); j=rng.integers(0,20000,nmc); sim+=xypq(e,c[2][j],c[0][j,0],c[1][j,0]).T/len(names)
        return np.mean(ob,0),sim
    oo,so=pub(OLD,J21); on,sn=pub(NEW,None); w=[len(OLD)/(len(OLD)+len(NEW)),len(NEW)/(len(OLD)+len(NEW))]
    for lab,o,s in (('old 11',oo,so),('new 8',on,sn),('all 19',w[0]*oo+w[1]*on,w[0]*so+w[1]*sn)):
        mu=s.mean(0); S=np.linalg.inv(np.cov(s.T)); d=lambda z: np.einsum('...i,ij,...j',z,S,z); print('published procedure, %-6s mean'%lab,np.round(o,3),'chance: plain distance %.4f, ellipse %.4f'%((np.linalg.norm(s-mu,axis=1)>=np.linalg.norm(o-mu)).mean(),(d(s-mu)>=d(o-mu)).mean()),'| direction of mean varpi %d'%(np.degrees(np.arctan2(o[1],o[0]))%360))
    u=oo-so.mean(0); u/=np.linalg.norm(u); t=sn@u; print('p2 along the old direction: real %.3f, by discovery alone %.3f +- %.3f, chance as large %.4f as small %.4f'%(on@u,t.mean(),t.std(),(t>=on@u).mean(),(t<=on@u).mean()))
    Pa,eva,La=posterior([BY[x] for x in OLD+NEW],[cloud(BY[x],finds(excl=x,before=J21 if x in OLD else None),rng,n=20000) for x in OLD+NEW]); print('all 19 refitted:',summary(Pa,eva,La,0)); print('evidence for a cluster against none, 11 old: %.1f to 1, all 19: %.2f to 1 (free direction)'%(np.exp(ev),np.exp(eva)))
    WN=[o['name'] for o in ALL if o['el'][0]>230 and o['el'][0]*(1-o['el'][1])>30 and o['arc']>200 and o['name'] not in B19]; print('wider list',WN); Q=report('WIDER (a>230 q>30), BB19 direction',B19,WN,bf=Time('2018-07-01').jd); print(summary(*Q[:3],0))
    SA=[o['name'] for o in ALL if 150<o['el'][0]<1000 and o['el'][0]*(1-o['el'][1])>42 and o['arc']<=200 and o['name'][:4]=='2026']; print('short arcs',[(x,round(np.degrees(real(BY[x])[0][0]))) for x in SA]); report('SHORT ARCS, no weight',OLD,SA); print('sec %.0f'%(time.time()-t0))
