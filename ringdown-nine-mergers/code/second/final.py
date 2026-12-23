# last numbers: lean and scatter from MY relativity injections, same estimator as in joint2.py; also the re-weighted population prior in my own program B
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from joint2 import LT,f
from score import *
def LBI(z): s=z['B'][:,5:7].astype(float); return LT(s,np.ones(len(s)))
O={n:[LA(np.load(f'{D}/on_{n}.npz')),LT(*(lambda z:(z['s'].astype(float),z['w']))(np.load(f'{D}/tail_{n}.npz'))),LBI(np.load(f'{D}/on_{n}.npz'))] for n in N9}
J=[st(sum(O[n][k] for n in N9)) for k in range(3)]; print('nine events: A',f(J[0]),'| B filled tails',f(J[1]),'| B plain samples',f(J[2]))
for tags in (('gr',),('ge',),('gr','ge')):
    I={n:[[LA(z),LBI(z)] for t in tags for fn in sorted(glob.glob(f'{D}/inj/{t}_{n}_[0-9]*.npz')) for z in [np.load(fn)]] for n in N9}
    c=[len(v) for v in I.values()]
    if min(c)<2: print(tags,'too few',c); continue
    for k,nm in ((0,'A'),(1,'B')):
        r=np.random.default_rng(5); P=np.array([st(sum(I[n][r.integers(len(I[n]))][k] for n in N9)) for _ in range(1500)]); S=np.array([st(a[k]) for v in I.values() for a in v]); bs=np.std([np.mean([st(sum(v[i][k] for v,i in zip(vv,[r.integers(len(v)) for v in vv])))[1] for _ in range(30)]) for vv in [[[v[i] for i in r.integers(0,len(v),len(v))] for v in I.values()] for _ in range(40)]]); x=J[k][1]; b,s=P[:,1].mean(),P[:,1].std(); e=np.hypot(s,bs)
        print('+'.join(tags),nm,f'{len(S)} injections {min(c)}-{max(c)} per event: single: mean median {S[:,1].mean():+.3f} +- {S[:,1].std()/len(S)**.5:.3f}, 0 in 90% {np.mean((S[:,0]<=0)&(S[:,2]>=0)):.2f}; joint: lean {b:+.3f} +- {bs:.3f}, scatter {s:.3f}, 90% interval covers 0 in {np.mean((P[:,0]<=0)&(P[:,2]>=0)):.2f}; CORRECTED {x-b:+.3f} +- {e:.3f}; relativity catalogues at or above {np.mean(P[:,1]>=x):.2f}; 95% point {np.percentile(P[:,1],95):+.3f}; rule of the first program: '+('COMES BACK' if x>np.percentile(P[:,1],95) else 'DISFAVOURED' if x-b<.11-1.645*s else 'UNDECIDED'),flush=True)
