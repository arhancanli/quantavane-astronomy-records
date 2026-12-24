"""Referee: spread of the reach over several fits, composite reach, chance of the counts with everything folded, limits on density for each slope."""
import sys; import importlib.util as iu, numpy as np, json, glob; from scipy.stats import poisson; from scipy.optimize import brentq
B=sys.argv[1]; src=open(B+'/code/ref_answer.py').read().split("fits=dict(")[0].replace("h0=F.fit","h0=F.fit"); exec(src)
ns=open(B+'/code/ref_answer.py').read(); i=ns.index("ys={int(r[0])"); j=ns.index("QQ=("); exec(ns[i:j]); QQ=(2.5,2.8,3.,3.5,4.); Hs=np.array(Hs,float)
sets={'19-22':b[1:4],'20-23':b[2:5],'21-24':b[3:6],'22-25':b[4:7],'19-26':b[1:8],'22-28':b[4:]}; X={}
for k,u in sets.items():
    h=mono(F.fit(u,W,40)); X[k]=np.array([F.isoexp('G',x,h)[0] for x in Hs])*POST; print('fit on H %s: '%k,'exposure H 17 %.0f, 19 %.0f, 20 %.0f, 21 %.1f, 22.1 %.2f, 23 %.2f'%tuple(np.interp((17,19,20,21,22.1,23),Hs,X[k])),'| finds at 0.1:',{q:round(fold(Hs,X[k],q),2) for q in QQ},'| Engelhardt window %.0f (printed 96)'%fold(Hs,X[k]/POST*(sum(yf[y] for y in (2010,2011,2012))+5*yf[2010]),3.5,1.,5.,19.1,19.1))
# composite: each size takes the fit made on asteroids of its own size (H<20: 19-22, 20: 20-23 ... 23 and fainter: 22-25), log mean of neighbours
own={12:('19-22',),14:('19-22',),16:('19-22',),17:('19-22',),18:('19-22',),19:('19-22','20-23'),20:('19-22','20-23'),21:('20-23','21-24'),22.1:('21-24','22-25'),23:('22-25',),24:('22-25','22-28'),25:('22-28',)}
C=np.array([np.exp(np.mean([np.log(X[k][i]) for k in own[float(x) if x%1 else int(x)]])) for i,x in enumerate(Hs)])
Lh=np.array(sorted(lane)); LY=np.array([lane[x]['post'] for x in Lh]); rt=np.interp(Lh,[18,19.5,20.5,21.5,22.5,23.5,24.5],[1.48,1.75,2.11,2.18,2.13,1.24,.71]); LC=LY/rt
print('composite exposure since 1I',{float(x):float('%.3g'%y) for x,y in zip(Hs,C)},'\n lane/composite',{float(x):round(lane[x]['post']/y,2) for x,y in zip(Hs,C)})
rng=np.random.default_rng(3); s=.5; z=np.exp(s*rng.normal(size=200000)); zz=np.exp(.35*rng.normal(size=200000))
def out(nm,H,Y,Hm):
    print(nm,'sizes from H %d'%Hm)
    for q in QQ:
        E=fold(H,Y,q,Hmin=Hm); f=lambda n:np.mean(np.exp(-E*n/.1*z))-.05
        print('   q %.1f: expected %.2f | chance of none: plain %.2g, reach error 0.35 dex-e %.2g, 0.5 %.2g | of two or fewer, 0.5: %.2g | 95%% limit on inert density H<22: %.3f'%(q,E,np.exp(-E),np.mean(np.exp(-E*zz)),np.mean(np.exp(-E*z)),np.mean(poisson.cdf(2,E*z)),brentq(f,1e-5,50)))
for Hm in (5,17,19): out('REFEREE composite',Hs,C,Hm)
for Hm in (5,17): out('LANE reach divided by its own asteroid control, size by size',Lh,LC,Hm)
out('LANE as is',Lh,LY,5)
i=list(Hs).index(22.1); T=C[i]*(POST+PRE)/POST; print('1I size: exposure since %.2f, whole %.2f -> density today %.3f, chance of none at 0.2 %.2f; range over fits: since %.2f to %.2f'%(C[i],T,1/T,np.mean(np.exp(-.2*C[i]*z)),min(v[i] for v in X.values()),max(v[i] for v in X.values())))
print('n(H<22) that gives one find 2010.5-2026.98:',{q:round(.1/(fold(Hs,C,q)*(POST+PRE)/POST),4) for q in QQ})
np.savez(B+'/data/composite.npz',Hs=Hs,C=C,**{'f_'+k:v for k,v in X.items()})
