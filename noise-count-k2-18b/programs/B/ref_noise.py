"""How much do public reductions of the SAME light differ, and are neighbouring channels of the difference alike?"""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import csv,numpy as np
from itertools import combinations
D=ROOT+'data/'
def rd(f): return np.array([[float(x) for x in r] for r in list(csv.reader(open(D+f)))[1:]])
def auth(p,s):
    d=rd(f'spec_{p}_{s}.csv'); return d[:,0],d[:,1],d[:,2],d[:,3]
def luq(s):
    d=rd(f'luque_{s}_K2-18b_MIRI_LRS_R70.csv'); return d[:,0],d[:,1],d[:,2],d[:,3:].mean(1)
rng=np.random.default_rng(3)
def lag(x): x=x-x.mean(); return (x[1:]*x[:-1]).sum()/(x*x).sum()
def rep(n,y1,e1,y2,e2):
    d=y1-y2; v=e1**2+e2**2; m=(d/v).sum()/(1/v).sum(); d=d-m; N=len(d); c=(d*d/v).sum()/(N-1); z=np.array([lag(rng.standard_normal(N)) for _ in range(4000)])
    s=np.sqrt((d*d).sum()/(N-1)/2); r=lag(d/np.sqrt(v)); eb=np.sqrt((e1**2).mean()),np.sqrt((e2**2).mean())
    print('%-34s n %2d errors %3.0f %3.0f ppm | rms of difference/sqrt2 %3.0f ppm = %.2f, %.2f of the errors | chi2r diff %.2f | lag-1 %+.2f (white %+.2f +- %.2f, p %.3f)'%(n,N,*eb,s,s/eb[0],s/eb[1],c,r,z.mean(),z.std(),(z>=r).mean())); return s
cut={'K2-18b':(5.7,11.9),'TOI-270d':(5.4,11.),'TOI-732c':(5.7,11.9)}
for p,(lo,hi) in cut.items():
    a,b=auth(p,'JExoRES'),auth(p,'JexoPipe'); k=(a[0]>lo)&(a[0]<hi); rep(p+' JExoRES-JexoPipe',a[2][k],a[3][k],b[2][k],b[3][k])
L={s:luq(s) for s in('SPARTA','exoTEDRF','Eureka')}; k=(L['SPARTA'][0]>5.3)&(L['SPARTA'][0]<11.9)
for s,t in combinations(L,2): rep(f'K2-18b {s}-{t}',L[s][2][k],L[s][3][k],L[t][2][k],L[t][3][k])
# authors (their bins) against Luque: Luque rebinned by overlap to the authors' bins, errors propagated
def reb(w,h,y,e,W,H):
    M=np.array([[max(0,min(a+b,c+d)-max(a-b,c-d)) for c,d in zip(w,h)] for a,b in zip(W,H)]); M=M/e**2; M/=M.sum(1,keepdims=True); return M@y,np.sqrt((M**2)@e**2)
for q in('JExoRES','JexoPipe'):
    a=auth('K2-18b',q); k=(a[0]>5.7)&(a[0]<11.8)
    for s in L:
        y,e=reb(L[s][0],L[s][1]/2 if L[s][1][0]>.2 else L[s][1],L[s][2],L[s][3],a[0],a[1]); rep(f'K2-18b {q}-{s}(rebinned)',a[2][k],a[3][k],y[k],e[k])
print('bin half widths: authors',np.round(auth('K2-18b','JExoRES')[1][[0,10,20,-1]],3),'Luque column',L['SPARTA'][1][0],'spacing',np.diff(L['SPARTA'][0])[0])
print('--- scatter about a flat line, in ppm (weighted) and in units of the errors; lag-1 of the spectrum itself')
S={f'{p} {q}':tuple(x[(auth(p,q)[0]>lo)&(auth(p,q)[0]<hi)] for x in auth(p,q)) for p,(lo,hi) in cut.items() for q in('JExoRES','JexoPipe')}
S.update({'K2-18b '+s:tuple(x[(L[s][0]>5.3)&(L[s][0]<11.9)] for x in L[s]) for s in L})
for p in('GJ1214b','L168-9b','GJ367b'): d=rd(f'spec_{p}_one.csv'); S[p]=(d[:,0],d[:,1],d[:,2],d[:,3])
for n,(w,h,y,e) in S.items():
    W=1/e**2; m=(y*W).sum()/W.sum(); N=len(y); z=np.array([lag(rng.standard_normal(N)) for _ in range(4000)]); r=lag((y-m)/e); print('%-22s n %2d error %3.0f scatter %3.0f ppm ratio %.2f chi2 %.1f | lag-1 %+.2f p %.3f'%(n,N,np.sqrt((e*e).mean()),np.sqrt(((y-m)**2).sum()/(N-1)),np.sqrt((W*(y-m)**2).sum()/(N-1)),(W*(y-m)**2).sum(),r,(z>=r).mean()))
