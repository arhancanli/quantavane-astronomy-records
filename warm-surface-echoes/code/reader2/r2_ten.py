"""Program 1 against program 2 on the ten loudest events with converged statistics of program 1."""
import numpy as np,json,os
E=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; AG=np.array([0,.03,.05,.07,.09,.11,.14,.18,.24,.35]); KG=np.arange(-13,35.01,.5); NT=60000
def limit(T,t):
    c=np.array([np.mean(x<=t) for x in T]); r=np.minimum.accumulate(c/max(c[0],1e-9)); i=np.nonzero(r<=.1)[0][0]; a,b=np.log(max(r[i-1],1e-5)),np.log(max(r[i],1e-5)); return AG[i-1]+(AG[i]-AG[i-1])*(a-np.log(.1))/(a-b),c[0]
ten='GW250114_082203 GW240920_124024 GW230814_230901 GW250207_115645 GW231226_101520 GW241127_061008 GW240621_195059 GW240615_113620 GW250813_021200 GW241225_082815'.split(); p2=json.load(open(E+'data/prog2_on.json')); res=json.load(open(E+'data/result.json')); r=[]
for fam,s in(('int+','+'),('int-','-')):
    for k in(-10,0,10,20,30):
        j=int(np.argmin(abs(KG-k))); T=0; t=0; q=np.random.default_rng(1)
        for n in ten: T=T+np.load(E+f'map/out/{n}.npz')[fam][j][:,q.integers(600,size=NT)]; t+=np.load(E+f'map/sealed/{n}.npz')[fam][j,0]
        l,cb=limit(T,t); r.append(l/p2[f'{k}{s}']['limit']); print('%s k=%3d program 1 converged %.3f (lane %s) program 2 %.3f ratio %.2f P(T<=obs|noise) %.3f'%(fam,k,l,res[fam]['ten'].get(str(k)) or res[fam]['ten'].get(str(float(k))),p2[f'{k}{s}']['limit'],r[-1],cb))
print('RESULT ratios %.2f to %.2f, median %.2f, beyond 1.5: %d'%(min(r),max(r),np.median(r),sum(x<1/1.5 or x>1.5 for x in r)))
