import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L, time
from life_lib import library
N=int(sys.argv[1]); K=int(sys.argv[2]); P=L.Planet('TOI-270d',N=N); a=L.load('TOI-270d','JExoRES'); lib=library(P.nu); b=P.depth(); rng=np.random.default_rng(11)
Q=L.Planet('TOI-270d',seed=99); mq,sq,oq=Q.depth(); i=rng.choice(np.where(oq)[0],K); lev=(np.log(10)*(-6+7*rng.random(K)))[:,None]; D=mq[i]+sq[i][:,None]*lev+rng.standard_normal((K,len(a)))*a[:,3]
pb=L.pre(b,a[:,3]); z=L.lnZ(D,pb)
for n in sys.argv[3].split(','):
    B=np.exp(L.lnZ(D,L.pre(P.depth(*lib[n]),a[:,3]))-z); hot=Q.T[i]*0+sq[i]; k=np.argsort(hot); print(N,n,'mean B %.3f +- %.3f'%(B.mean(),B.std()/K**.5),'P(ln B>=2) %.4f'%(B>np.exp(2)).mean(),'by scale height quartile',[round(float(q.mean()),2) for q in np.array_split(B[k],4)],'max',round(float(B.max()),1),flush=True)
    # exact form with rare large values cut on both sides: E0[B; B<b] = P1(B<b)
    m1,s1,o1=Q.depth(*lib[n]); j=rng.choice(np.where(o1)[0],K); D1=m1[j]+s1[j][:,None]*lev+rng.standard_normal((K,len(a)))*a[:,3]; pm=L.pre(P.depth(*lib[n]),a[:,3]); B1=np.exp(np.clip(L.lnZ(D1,pm)-L.lnZ(D1,pb),-50,300))
    for b_ in (3,10,20): x=B*(B<b_); y=(B1<b_); print('   cut',b_,'E0[B;B<b] %.3f +- %.3f   P1(B<b) %.3f +- %.3f'%(x.mean(),x.std()/K**.5,y.mean(),(y.mean()*(1-y.mean())/K)**.5))
