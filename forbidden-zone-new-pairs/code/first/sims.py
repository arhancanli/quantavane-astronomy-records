# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# simulated catalogues with and without the gap / the spin change; python forb_sims.py TRUTH NCAT SEED
import sys; from gapcore import *; import time
tr,nc,seed=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); rng=np.random.default_rng(seed); T=[e for e in table(OLD) if e['m1'][0]>=CMIN and np.isfinite(e['chi'][0])]; ED=[errs(e) for e in T if e['m1'][0]>=EDGE]; EC=[errs(e) for e in T if e['m1'][0]<EDGE]
k,n=json.load(open(D_+'zeta_old.json')); ze=np.random.default_rng(5).beta(k+1,n-k+1,NL); c1=np.cumsum(H1*np.gradient(M1)); c1/=c1[-1]; ND=60; out=[]; t0=time.time()
for cat in range(nc):
    d=rng.integers(NL); L=G if tr=='G' else N; C=cum(L['beta'][d]); lo,hi=(GLO[d],GHI[d]) if tr=='G' else (GL,GH); zt=ze[d]
    ZG=[];ZN=[];K=[];Q=[];CL=[];BL=[];SG=[];isD=[]
    while len(K)<ND:
        m1=np.interp(rng.random(),c1,M1)
        if m1<22: continue
        i=np.argmin(abs(M1-m1)); row=C[i]; tot=np.interp(m1,M2,row)
        while True:
            m2=np.interp(rng.random()*tot,row,M2)
            if tr!='G' or m2<lo or m2>hi: break
        wide=(m1>lo) if tr=='G' else (rng.random()<zt); chi=rng.uniform(-W,W) if wide else L['mu_chi_eff_low'][d]+10**L['log_sigma_chi_eff_low'][d]*rng.normal()
        E=ED if m1>=EDGE else EC; er=E[rng.integers(len(E))]; s1,s2,rho,sc=er; a=rng.normal(size=3); l1=log(m1)+s1*a[0]; l2=log(m2)+s2*(rho*a[0]+np.sqrt(1-rho**2)*a[1]); ch=chi+sc*a[2]
        x,y,c,w=pseudo(l1,l2,ch,er,400,rng); x,y=np.maximum(x,y),np.minimum(x,y); o=np.argsort(x); med=np.interp(.5,np.cumsum(w[o])/w.sum(),x[o])
        if med<CMIN: continue
        a1,b1,g1,u=spinvec(x,y,c,w*lpchi(c,y/x),ze); CL.append(a1);BL.append(b1);SG.append(g1)
        if med>=EDGE: zg,zn,pg,pa=zvec(x,y,w); ZG.append(zg);ZN.append(zn);K.append(pg)
        isD.append(med>=EDGE)
    ZG,ZN,K,CL,BL,SG,isD=map(np.array,(ZG,ZN,K,CL,BL,SG,isD)); r=[]
    for nd in (20,30,40,50,60):
        q=np.where(np.cumsum(isD)<=nd)[0]; A=oddsA(ZG[:nd],ZN[:nd]); Bb=oddsA(CL[q],BL[q]); r+=[A[0],A[1],K[:nd].sum(),(K[:nd]>.5).sum(),Bb[0],Bb[1],len(q),A[3]]
    out.append(r)
    if cat%10==0: np.save(S_+f'sims_{tr}_{seed}.npy',np.array(out)); print(cat,round(time.time()-t0),flush=True)
np.save(S_+f'sims_{tr}_{seed}.npy',np.array(out)); print('RESULT',tr,len(out),'catalogues',round(time.time()-t0),'s')
