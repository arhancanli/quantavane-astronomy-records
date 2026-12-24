# twin test for every star of the table: real pairs with full orbits (all types), and red pairs with measured separations for hosts below 0.4 suns
import sys,os; H='./'; sys.path.insert(0,H+'check2'); os.chdir(H+'check2'); exec(open(H+'code/np_pairs.py').read())
import gzip; W.update({k:v for k,v in pickle.load(open(D+'widB.pkl','rb')).items() if k not in W}); S1=json.load(open(D+'full_samp.json')); S2=json.load(open(D+'full_two.json')); el={}
for p in('el','elB'):
    for g in('main','supp'):
        for q in csv.DictReader(open(D+f'{p}_{g}.csv')): el.setdefault((q['source_id'],q['solution_type']),q)
P=[]
for s,o in K.items():
    a=np.array(R3[s])
    if len(a)<5 or s not in W: continue
    t=a[:,0]+(2400000 if a[0,0]<1e6 else 0); v1,v2=pair(o,t); d=min(np.median(abs(a[:,1]-v1)+abs(a[:,2]-v2)),np.median(abs(a[:,2]-v1)+abs(a[:,1]-v2))); q=min(o[5]/o[6],o[6]/o[5])
    if d>4 or q<.85: continue
    w=np.array(W[s],float); w=w[np.isfinite(w[:,1])&np.isfinite(w[:,2])&(w[:,4]>10)]
    if not len(w): continue
    v1,v2=pair(o,w[:,0]); v1,v2=(v2,v1) if o[5]>o[6] else (v1,v2); dv=abs(v1-v2); j=(dv>=4)&(dv<=26); wt=(w[:,5]-v1)/np.where(abs(v2-v1)<.5,np.nan,v2-v1)
    if j.any(): P.append((s,q,dv[j],(w[:,2]**2-w[:,1]**2)[j],wt[j]))
T3=collections.defaultdict(list)
for a in tsv(D+'rv/k21_table3.tsv',['ID','HJD','RVel1','RVel2','RVel3']):
    if a[2] and a[3] and not a[4]: T3[a[0]].append((F(a[1])+(2400000 if F(a[1])<1e6 else 0),abs(F(a[2])-F(a[3]))))
te=collections.defaultdict(list); wd=collections.defaultdict(list)
for l in gzip.open(D+'rv/ap_vis.tsv.gz','rt'):
    if l[:18] in T3: a=l.rstrip('\n').split('\t'); te[l[:18]].append((F(a[8].strip()),F(a[9].strip())))
red={k for k,v in te.items() if np.nanmedian([x[0] for x in v])<3900 and np.nanmedian([x[1] for x in v])>3.8}
for l in gzip.open(D+'rv/ap_wid.tsv.gz','rt'):
    if l[:18] in red: a=[x.strip() for x in l.rstrip('\n').split('\t')]; wd[a[0]].append((F(a[1]),F(a[2]),F(a[3]),F(a[5]),F(a[4]))) if len(a)>=7 else None
RP={}
for s in red:
    w=np.array(wd.get(s,[])); X=[]
    if not len(w): continue
    if s in K: v1,v2=pair(K[s],w[:,0]); X=[(abs(a-b),x[2]**2-x[1]**2) for a,b,x in zip(v1,v2,w)]
    else:
        for t,dv in T3[s]:
            j=np.argmin(abs(w[:,0]-t))
            if abs(w[j,0]-t)<.3: X.append((dv,w[j,2]**2-w[j,1]**2))
    X=np.array([x for x in X if 4<=x[0]<=40 and np.isfinite(x[1])])
    if len(X): RP[s]=X
print('pairs with full orbits',len(P),'red pairs',len(RP),'red pairs with full orbits',sum(s in K for s in RP)); out={}; base=95.
for s,o in S2.items():
    a=S1[s]; mu,L,_=orbit(el[(s,a['st'])]); jd=np.array(o['jd']); rng=np.random.default_rng(3); m=np.nanmedian(np.abs(vel(mu+rng.normal(size=(600,7))@L.T,jd)),axis=0); M1=a['M1']; a1=mu[0]/mu[1]
    qs=np.linspace(.6,.9995,4000); ar=(M1*(1+qs))**(1/3)*(mu[5]/365.25)**(2/3); y=ar*(qs/(1+qs)-qs**5.5/(1+qs**5.5))-a1; i=np.where(np.sign(y[:-1])!=np.sign(y[1:]))[0]; q=qs[i[-1]] if len(i) else np.nan; b=q/(1+q)-q**5.5/(1+q**5.5); dv=m/b
    w=np.array(W[a['ap']],float); w=w[[int(np.argmin(abs(w[:,0]-x))) for x in jd]]; S=w[:,2]**2-w[:,1]**2; ok=np.isfinite(S)&(w[:,2]<150); g=np.array(o['g']); use=ok&(dv>=4)
    if not use.any(): out[s]=dict(k=None,n=None); print(s,a['ap'],'no use'); continue
    ep=sorted(set(g[use])); de=np.array([np.median(dv[use&(g==e)]) for e in ep]); sl=np.array([np.median(((S-base)/dv**2)[use&(g==e)]) for e in ep]); big=de>=.5*de.max(); A=np.median(sl[big]); dm=np.median(de[big]); lo,hi=.65*min(dm,17),1.5*min(dm,17); w0=[q/(1+q)-o['f2']*b,q/(1+q)+o['f2']*b]; hw=2*max(o['sf2'],.1)*b; k=n=0; J=[]
    for p in P:
        j=(p[2]>=lo)&(p[2]<=hi)
        if not j.any(): continue
        x=(p[3][j]-base)/p[2][j]**2; n+=1; k+=int(np.median(x)<=A); J.append(np.mean([(u<=A) and (min(abs(z-w0[0]),abs(z-w0[1]))<hw) for u,z in zip(x,p[4][j]) if z==z] or [0]))
    rk=rn=0; ra=0; mx=np.nanmax(S[use])
    for X in RP.values():
        j=(X[:,0]>=.6*min(dv.max(),30))&(X[:,0]<=1.3*min(dv.max(),30))
        if j.any(): rn+=1; rk+=int(np.median(X[j,1])<=mx); ra+=int(np.median((X[j,1]-base)/X[j,0]**2)<=A)
    isred=M1<.4; out[s]=dict(q=float(q),dv=float(dv.max()),dm=float(dm),A=float(A),k=k,n=n,joint=float(np.mean(J)) if J else None,rk=rk,rn=rn,ra=ra,red=bool(isred),snr=float(np.median(w[:,4])),Smed=float(np.median(S[use])),Smax=float(mx))
    print(s,a['ap'],f"M1 {M1:.2f} twin q {q:.2f} dv max {dv.max():.0f} typical {dm:.0f} | S/N {np.median(w[:,4]):.0f} excess/dv2 {A:.2f} | pairs {k}/{n}, with velocity {100*np.mean(J) if J else 0:.1f}% | red pairs: largest width {rk}/{rn}, slope {ra}/{rn}{' <- RED HOST' if isred else ''}",flush=True)
json.dump(out,open(D+'full_twin.json','w')); print('RESULT twin',len(out))
