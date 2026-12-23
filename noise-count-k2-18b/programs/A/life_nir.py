"""C3: CH4 and CO2 of K2-18 b from the near infrared (NIRSpec G395H, Luque et al. exoTEDRF reduction, zenodo 15685551); each detector has its own free level."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L
from scipy.stats import qmc
HU=sys.argv[1]=='hu'; g=np.arange(1900,6080 if HU else 3750,.002); X={}
for b,f,m in [('CH4','ch4_nir',16.04),('CO2','co2_nir',44.),('H2O','h2o_nir',18.)]: X[b]=L.lbl([L.R+f'data/hitran/{f}.par']+([L.R+f'data/hitran/{f[:-3]}n2.par'] if HU else []),m,grid=g,cache=L.R+f'data/xsN{int(HU)}_{b}.npy')
if HU: q=np.genfromtxt(L.R+'data/hu_fig4.csv',delimiter=','); D=[q[q[:,4]==0],q[q[:,4]==1]]
else: D=[np.genfromtxt(L.R+f'data/luque_{sys.argv[1]}_K2-18b_NIRSpec_G395H_NRS{k}_R200.csv',delimiter=',',skip_header=1) for k in(1,2)]
D=[d[(1e4/(d[:,0]-d[:,1])<g[-1]-5)&(1e4/(d[:,0]+d[:,1])>1905)] for d in D]; det=np.r_[np.zeros(len(D[0])),np.ones(len(D[1]))].astype(int); d=np.vstack([q[:,:4] for q in D]); o=np.argsort(d[:,0]); d=d[o]; det=det[o]
rs=np.random.default_rng(3); ns=24; nu=[]
for w,h in d[:,:2]:
    e=1e4/np.linspace(w+h,w-h,7)
    for a,b in zip(e[:-1],e[1:]):
        i0,i1=int((a-1900)/.002),int((b-1900)/.002); q=np.argsort(X['CH4'][i0:i1])+i0; nu+=[q[int((c+rs.random())/4*len(q))] for c in range(4)]
nu=np.array(nu); q=L.PL['K2-18b']; N=65536 if HU else 16384
class PN(L.Planet):
    def __init__(s,i0=0,n=4096):
        global Uall
        s.q=q; s.Rp=q['R']*L.RE; s.Rs=q['S']*L.RS; s.g=L.G*q['M']*L.ME/s.Rp**2; s.nb=len(d); s.ns=ns; s.N=N; s.N=n; U=Uall[i0:i0+n]
        s.T=np.maximum(600*U[:,0],5); s.lPc=np.log(10.)*(-6+7*U[:,1]); s.phi=U[:,2]; s.wX=np.zeros(n); s.U=U
        s.kc=np.exp(np.interp(g[nu],[1900,2400,3000,3750,4200,4700,5200,6080],np.log([5e-47,2e-47,1e-46,2e-45,6e-45,3e-45,5e-46,1e-46])))   # H2 collisions, rough; no effect below clouds
Uall=qmc.Sobol(7,seed=2).random(N)
def run(base):
    w=1/d[:,3]**2; y=d[:,2].copy(); Lk=[];OK=[];WB=[];T=[]
    for k in(0,1): j=det==k; y[j]-=np.average(y[j],weights=w[j])
    for i0 in range(0,N,4096):
        p=PN(i0); p.base=base; p.wb=np.stack([10**(-11+11*p.U[:,{'CH4':3,'CO2':4,'H2O':5}[b]]) for b in base],1); p.xs={b:np.maximum(X[b][nu],1e-29).astype(float) for b in base}
        m,sl,ok=p.depth()
        for k in(0,1): j=det==k; m[:,j]-=(m[:,j]*w[j]).sum(1)[:,None]/w[j].sum()
        Lk.append(np.where(ok,-.5*((y-m)**2*w).sum(1),-1e9)); OK.append(ok); WB.append(p.wb); T.append(p.T)
    l=np.concatenate(Lk); mx=l.max(); W=np.exp(l-mx); p.wb=np.concatenate(WB); p.T=np.concatenate(T); return mx+np.log(W.sum()/np.concatenate(OK).sum()),-2*mx,W/W.sum(),p
def q3(x,w): o=np.argsort(x); c=np.cumsum(w[o]); return x[o][np.searchsorted(c,[.16,.5,.84])]
full=['CH4','CO2','H2O']; Z={}
for b in (full,['CO2','H2O'],['CH4','H2O'],['CH4','CO2']): Z[tuple(b)]=run(b)
z,x2,W,p=Z[tuple(full)]; print(sys.argv[1],'points',len(d),'chi2 best %.1f ESS %.0f'%(x2,1/(W**2).sum())); mu=1/((1-p.wb.sum(1))/2.304+sum(p.wb[:,i]/L.MW[b] for i,b in enumerate(full)))
for i,b in enumerate(full):
    r=tuple(c for c in full if c!=b); lx=np.log10(p.wb[:,i]*mu/L.MW[b]); print(b,'ln B %.1f'%(z-Z[r][0]),'log X 16/50/84',np.round(q3(lx,W),2))
print('chi2 without CH4 / CO2: %.1f %.1f'%(Z[('CO2','H2O')][1],Z[('CH4','H2O')][1])); print('T',np.round(q3(p.T,W)))
