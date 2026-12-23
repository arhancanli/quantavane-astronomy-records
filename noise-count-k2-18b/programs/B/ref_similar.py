"""Light extra: (1) lag-1 of all control and target spectra together: is neighbour correlation seen at all? (2) is the scatter of the control planets beyond their errors peculiar to one reduction? (published table 2 of Binet 2026)"""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,io,contextlib,numpy as np
sys.path.insert(0,ROOT+'B')
with contextlib.redirect_stdout(io.StringIO()): import ref_noise as N
rng=np.random.default_rng(6); G={'other five planets':['TOI-270d JExoRES','TOI-732c JExoRES','GJ1214b','L168-9b','GJ367b'],'K2-18 b (JExoRES)':['K2-18b JExoRES'],'all six':['K2-18b JExoRES','TOI-270d JExoRES','TOI-732c JExoRES','GJ1214b','L168-9b','GJ367b']}
def nr(k): w,h,y,e=N.S[k]; m=(y/e**2).sum()/(1/e**2).sum(); return (y-m)/e
def pool(L): return sum((x[1:]*x[:-1]).sum() for x in L)/sum((x*x).sum() for x in L)
for g,ks in G.items():
    L=[nr(k) for k in ks]; r=pool(L); o=[]
    for phi in(0,.15,.3):
        z=[]
        for _ in range(4000):
            q=[]
            for x in L:
                u=rng.standard_normal(len(x))
                for j in range(1,len(x)): u[j]=phi*u[j-1]+np.sqrt(1-phi*phi)*u[j]
                q.append(u-u.mean())
            z.append(pool(q))
        z=np.array(z); o.append('phi %.2f: expected %+.2f +- %.2f, chance of a value this low %.3f, this high %.3f'%(phi,z.mean(),z.std(),(z<=r).mean(),(z>=r).mean()))
    print(g,'pooled lag-1 %+.2f |'%r,' | '.join(o))
from scipy.stats import chi2
for n,c,nu in(('L 168-9 b Eureka',75.3,46),('L 168-9 b CASCADE (errors x0.8 undone)',62.5*.64,46),('L 168-9 b ExoTiC',52.8,46),('GJ 367 b SPARTA',17.3,10),('GJ 1214 b SPARTA',25.5,13)): print('%-42s scatter/error %.2f, chance %.4f'%(n,np.sqrt(c/nu),chi2.sf(c,nu)))
