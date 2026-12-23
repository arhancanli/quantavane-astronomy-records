"""Third program: planted Saturn copies in noise-free curves of the 10 most informative cool planets, priors deliberately wrong (limb darkening, eccentricity/star density). Uses the first program's transit code, own harness.
A true ring must never get odds below 1 in a noise-free curve; how far below it goes is the size of the false exclusion."""
import sys,os; sys.path.insert(0,'code'); os.environ['S2']='tmp'; os.environ.setdefault('S1','data/s1v2'); sys.argv=['x','.15','0','phot','0','1']
import numpy as np,json,time,rings_run2 as U; F,Q,R,S=U.F,U.Q,U.R,U.S; import csv
names=['TOI-201 b','TOI-1670 c','TOI-199 b','HD 17156 b','Kepler-1514 b','KOI-319 b','Kepler-289 c','TOI-2010 b','NGTS-35 b','TOI-2589 b']
T={r['id']:r['pl_name'] for r in csv.DictReader(open('data/targets.csv'))}; rng=np.random.default_rng(3)
SET=(('right priors',(0,0),0.),('limb darkening off by +0.12,-0.12',(.12,-.12),0.),('off by -0.12,+0.12',(-.12,.12),0.),('density off by +0.35 (e=0.12 unseen, planet near closest point)',(0,0),-.35),('density off by -0.35',(0,0),.35))
res={k[0]:[] for k in SET}
for r in S.itertuples():
    if T.get(r.id) not in names: continue
    z=dict(np.load(f'data/s2v3/{r.id}.npz',allow_pickle=True)); s=json.load(open(os.environ['S1']+f'/{r.id}.json')); L=dict(np.load(f'data/lc/{r.id}.npz')); tt={int(a):b for a,b in s['ttv'].items()}; TT=s['T14']
    O,_,n,W=Q.prep(L,r,ttv=tt,T14=TT); C=F.Curve(Q.fold(O,TT),r.pl_orbper,TT,W); C.e=C.e*float(z['beta']); p=z['p'].copy(); p[5]=0; slr=float(z['slr']); lr=float(z['lr'])
    for h in range(2):
        g=np.unravel_index(rng.choice(F.WG.size,p=F.WG.ravel()),F.WG.shape); q,d=F.QS[g[0]],F.DS[g[1]]; N,sc=F.geo(R.SATURN,q,d); pp=p.copy(); y=C.model(pp,N,sc); C.y=y
        for nm,du,dl in SET:
            t0=time.time(); 
            pr=F.Prior(np.array([p[3],p[4]])+np.array(du),None if lr!=lr else p[2]+dl,slr); b,X,_=F.pair(C,pp,pr,R.SATURN); l=U.lB(X-b[1]); res[nm].append(l); print('%-14s q %.2f angle %4.0f sd(ln density) %.2f | %-60s ln odds for the true ring %.2f  %.0fs'%(T[r.id],q,np.degrees(d),slr,nm,l,time.time()-t0),flush=True)
for k,v in res.items(): v=np.array(v); print('SUMMARY %-62s n %d median %.2f, below 0: %d, below -1: %d, below -2: %d, above 5: %d'%(k,len(v),np.median(v),(v<0).sum(),(v<-1).sum(),(v<-2).sum(),(v>5).sum()))
print('RESULT plant done')
