"""Between-team scatter for K2-18 b in units of the Cambridge errors, with the neighbour correlation that rebinning itself makes; and are the quoted errors large enough to hold it?"""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'B')
import io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()): import ref_noise as N
rng=np.random.default_rng(8); F=[];G=[]
for q in('JExoRES','JexoPipe'):
    a=N.auth('K2-18b',q); k=(a[0]>5.7)&(a[0]<11.8); K=k.sum()
    for s in N.L:
        L=N.L[s]; y,e=N.reb(L[0],L[1],L[2],L[3],a[0],a[1]); d=(a[2]-y)[k]; w=1/a[3][k]**2; d=d-(d*w).sum()/w.sum(); f2=(d*d*w).sum()/(K-1)/2; r=N.lag(d*np.sqrt(w)); z=[]
        for _ in range(3000):
            u=a[3]*.5*rng.standard_normal(len(a[0]))*np.sqrt(2)*.7; g,_e=N.reb(L[0],L[1],L[3]*rng.standard_normal(len(L[0])),L[3],a[0],a[1]); z.append(N.lag(((u-g)[k])*np.sqrt(w)))
        tot=np.sqrt(e[k]**2+f2*a[3][k]**2); F.append(f2); G.append(r-np.mean(z)); print(q,s,'team scatter^2 = %.2f of quoted variance (half of the difference)'%f2,'lag-1 %+.2f, white after rebinning %+.2f +- %.2f'%(r,np.mean(z),np.std(z)),'| other team error / quoted, median %.2f'%np.median(e[k]/a[3][k]),'| (other error + team scatter) / quoted, median %.2f'%np.median(tot/a[3][k]))
print('mean team scatter^2 %.2f -> if it comes ON TOP of the quoted errors they are too small by %.2f; extra lag-1 %.2f'%(np.mean(F),np.sqrt(1+np.mean(F)),np.mean(G)))
