# how firm is the share of relativity catalogues above the measured value? bootstrap over the injections; program A at three start times; without GW250331
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from final import *
r=np.random.default_rng(9)
def job(nm,obs,I,ev):
    x=st(sum(obs[n] for n in ev))[1]; sh=[];le=[]
    for _ in range(30): B={n:[I[n][i] for i in r.integers(0,len(I[n]),len(I[n]))] for n in ev}; P=np.array([st(sum(B[n][r.integers(len(B[n]))] for n in ev))[1] for _ in range(150)]); sh.append(np.mean(P>=x)); le.append(P.mean()); s=P.std()
    print(nm,'x %+.3f lean %+.3f +- %.3f corrected %+.3f, scatter %.2f, share above %.3f (bootstrap 5-95%%: %.3f to %.3f)'%(x,np.mean(le),np.std(le),x-np.mean(le),s,np.mean(sh),*np.quantile(sh,[.05,.95])),flush=True)
FN={n:sorted(glob.glob(f'{D}/inj/gr_{n}_[0-9]*.npz')) for n in N9}; ZI={n:[np.load(q) for q in FN[n]] for n in N9}; ZO={n:np.load(f'{D}/on_{n}.npz') for n in N9}; no=[n for n in N9 if n!=N9[0]]
for X0 in (7.,10.,13.): k=XS.index(X0); a={n:LA(ZO[n],k) for n in N9}; i={n:[LA(z,k) for z in ZI[n]] for n in N9}; job(f'A start {X0:.0f} M',a,i,N9); X0==10. and job('A start 10 M without GW250331',a,i,no)
i={n:[LBI(z) for z in ZI[n]] for n in N9}; b={n:O[n][1] for n in N9}; job('B',b,i,N9); job('B without GW250331',b,i,no); job('B without GW250727_180329',b,i,[n for n in N9 if n!=N9[3]])
