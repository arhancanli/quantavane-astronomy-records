"""Summary of the runs of program B"""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import numpy as np,os,sys
from scipy.stats import chi2,norm
sys.path.insert(0,ROOT+'B'); from ref_life import M25
L=ROOT+'B/lab/'; sg=lambda p:'%.1f'%norm.isf(p); p1=lambda c,n:(c+1)/(n+1)
def load(p,v,t=''):
    f=L+f'run_{p}_{v}{t}.npz'
    if not os.path.exists(f): return None
    q=np.load(f); return q['o'],[str(x) for x in q['names']],[str(x) for x in q['nulls']],int(q['K'])
print('=== DMS alone'); 
for v in('gas','flat','slope'):
    q=load('K2-18b',v,'_dms')
    if q is None: continue
    o,nm,nu,K=q
    for j,n in enumerate(nm):
        for st,sn in enumerate(('ln B','chi2 gain')):
            m=o[st].min(0)[j]; print(v,'|',n,'|',sn,'real two reductions',np.round(o[st][:,j,0],2),'|',' ; '.join('%s %.5f (%s)'%(a,p1((m[1+i*K:1+(i+1)*K]>=m[0]).sum(),K),sg(p1((m[1+i*K:1+(i+1)*K]>=m[0]).sum(),K))) for i,a in enumerate(nu)))
PM={}
for v in('gas','flat','slope'):
  for p in('K2-18b','TOI-270d','TOI-732c','GJ1214b','L168-9b','GJ367b'):
    q=load(p,v)
    if q is None: continue
    o,nm,nu,K=q; keep=[i for i,n in enumerate(nm) if n!='DMS (authors figure)']; o=o[:,:,keep]; nm=[nm[i] for i in keep]; m=o.min(1); M=m.max(1); R=m[0,:,0]; k=np.argsort(-R)
    print('===',v,p,'molecules',len(nm),'| best by ln B:',[(nm[i],round(float(R[i]),2)) for i in k[:4]],'number>=2:',int((R>=2).sum()))
    d=nm.index('DMS (own chart)'); c20=[nm.index(x) for x in M25 if x in nm]
    for i,a in enumerate(nu):
        s=slice(1+i*K,1+(i+1)*K); pb=p1((M[0,s]>=M[0,0]).sum(),K); pc=p1((M[1,s]>=M[1,0]).sum(),K); PM[v,p,a]=(pb,pc)
        t='   %-9s best of all: ln B %.4f (%s), chi2 %.4f | any ln B>=2: %.4f'%(a,pb,sg(pb),pc,(M[0,s]>=2).mean())
        if p[:2] in('K2','TO'): t+=' | DMS alone %.4f, any as good as DMS: all %.4f (%s), the %d gases of 2025 %.4f (%s), DMS or DMDS %.4f'%(p1((m[0,d,s]>=R[d]).sum(),K),p1((M[0,s]>=R[d]).sum(),K),sg(p1((M[0,s]>=R[d]).sum(),K)),len(c20),p1((m[0][c20][:,s].max(0)>=R[d]).sum(),K),sg(p1((m[0][c20][:,s].max(0)>=R[d]).sum(),K)),p1((m[0][[d,nm.index('DMDS')]][:,s].max(0)>=R[d]).sum(),K))
        print(t)
fi=lambda P:chi2.sf(-2*np.log(P).sum(),2*len(P))
print('=== joint')
T=['K2-18b','TOI-270d','TOI-732c']; C=['GJ1214b','L168-9b','GJ367b']; rng=np.random.default_rng(1)
for v in('gas','flat','slope'):
    for a in('quoted','team','x1.2','x1.3','team+corr','corr0.15','corr0.3'):
        if all((v,p,a) in PM for p in T):
            for st,sn in((0,'ln B'),(1,'chi2')):
                P=np.array([PM[v,p,a][st] for p in T]); pr=np.log(P).sum(); u=np.sort(rng.random((400000,10)),1)[:,:3]; b10=(np.log(u).sum(1)<=pr).mean(); u=np.sort(rng.random((400000,6)),1)[:,:3]; b6=(np.log(u).sum(1)<=pr).mean()
                t='%s %-9s %-5s three: %s joint %.5f (%s) | best three of ten %.4f, of six %.4f'%(v,a,sn,np.round(P,4),fi(P),sg(fi(P)),b10,b6)
                if a=='quoted' and all((v,c,a) in PM for c in C): c=np.array([PM[v,x,a][st] for x in C]); t+=' | controls %s joint %.4f, all six joint %.5f, ten with four at p=0.5: %.4f'%(np.round(c,4),fi(c),fi(np.r_[P,c]),fi(np.r_[P,c,[.5]*4]))
                print(t)
