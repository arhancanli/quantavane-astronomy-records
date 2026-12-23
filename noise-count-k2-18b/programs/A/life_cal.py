import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'A')
import numpy as np, os
from scipy.optimize import least_squares
if not os.path.exists(ROOT+'data/cia_fit.npy'): np.save(ROOT+'data/cia_fit.npy',np.array([[800.,2100],[-105.,-105]]))
import life_core as L
q=L.PL['K2-18b']; Rp=q['R']*L.RE; Rs=q['S']*L.RS; g=L.G*q['M']*L.ME/Rp**2
wl=np.arange(5.75,11.95,.1); rs=np.random.default_rng(0)
nu=np.array([[1e4/(w+(j+.5)/40*.1-.05) for j in range(40)] for w in wl]); ix=np.round((nu-820)/.002).astype(int)
PB=float(sys.argv[1]); FIX=float(sys.argv[2]) if len(sys.argv)>2 else 0
xs={b:np.maximum(L.lbl([L.R+f'data/hitran/{f}.par'],m,p=PB,cache=L.R+f'data/xs_{b}_{PB}.npy')[ix],1e-29) for b,f,m in [('CH4','ch4_mir',16.04),('CO2','iso7',44.)]}
cur={b:np.genfromtxt(L.R+f'data/fig3_{t}.csv',delimiter=',') for b,t in [('CH4','1.00_0.20_0.00'),('CO2','0.89_0.43_0.68')]}
obs={b:np.array([np.interp(np.linspace(w-.05,w+.05,21),*cur[b][cur[b][:,1]<3000].T).mean() for w in wl]) for b in cur}
kn=np.array([830,950,1100,1300,1550,1800.])
def mod(p,b):
    T=p[0]; c=p[1]; kc=np.exp(np.interp(nu,kn,p[2:])); mu=2.304*.99+.01*L.MW[b]; H=L.kB*T/(mu*L.mu_*g); path=np.sqrt(2*np.pi*Rp*H)*100; n1=1e5/(L.kB*T)*1e-6
    a=np.log(xs[b]*.01*n1*path)+np.log(10); k=np.log(kc*(n1*.99*.855)**2*path/np.sqrt(2))+2*np.log(10)
    x=L.Gf(a.astype(np.float32),k.astype(np.float32)); return ((c+2*Rp*H/Rs**2*1e6*(x-np.log(10))).mean(1))
f=lambda p:np.concatenate([mod(p,b)-obs[b] for b in obs]+[.3*(p[2:-2]-2*p[3:-1]+p[4:])])
best=None
for T0 in ((FIX,) if FIX else (250,400)):
    r=least_squares((lambda p:f(np.r_[FIX,p[1:]])) if FIX else f,[T0,2700]+[-105.]*len(kn),x_scale=[50,30]+[1]*len(kn))
    if best is None or r.cost<best.cost: best=r
p=best.x; print('T',round(p[0]),'level',round(p[1]),'ln k',np.round(p[2:],2),'k',np.exp(p[2:])); 
for b in obs: d=mod(p,b)-obs[b]; print(b,'rms ppm %.2f max %.1f'%(d.std(),abs(d).max()))
np.save(L.R+'data/cia_fit.npy',np.array([kn,p[2:]]))
mu=2.304; H=L.kB*p[0]/(mu*L.mu_*g); print('ppm per e-fold',2*Rp*H/Rs**2*1e6, 'H km',H/1e3)
# DMS and DMDS templates: invert the curves with the same T, level and CIA, X=5e-4
inv={}
for b,t,m in [('DMS','0.01_0.78_0.98',62.1),('DMDS','0.29_0.17_0.99',94.2)]:
    d=np.genfromtxt(L.R+f'data/fig3_{t}.csv',delimiter=','); d=d[d[:,1]<3000]; w=np.arange(5.62,11.99,.02); y=np.interp(w,d[:,0],d[:,1]); n=1e4/w
    mu=2.304+5e-4*m; H=L.kB*p[0]/(mu*L.mu_*g); path=np.sqrt(2*np.pi*Rp*H)*100; n1=1e5/(L.kB*p[0])*1e-6; sc=2*Rp*H/Rs**2*1e6
    k=np.log(np.exp(np.interp(n,kn,p[2:]))*(n1*.855)**2*path/np.sqrt(2))+2*np.log(10); ag=np.arange(-20,25,.05); xx=(y-p[1])/sc+np.log(10); ls=[]
    for kk,x in zip(k,xx):
        G_=L.Gf(ag.astype(np.float32),np.full(len(ag),kk,np.float32)); ls.append(np.interp(x,G_+1e-6*ag,ag))
    s=np.exp(np.array(ls))/(5e-4*n1*path*10); np.savetxt(L.R+f'data/tmpl_{b}.csv',np.c_[n[::-1],s[::-1]],delimiter=','); inv[b]=(n[::-1],s[::-1]); print(b,'peak sigma cm2 %.2e'%s.max(),'at',round(w[s.argmax()],2),'um; min %.1e'%s.min())
try:
    n,s=inv['DMDS']; q=L.nist('624920',n); m=(n>860)&(n<1770); print('DMDS NIST vs figure: corr of ln sigma',np.corrcoef(np.log(q[m]),np.log(s[m]))[0,1],'corr of sigma',np.corrcoef(q[m],s[m])[0,1])
except Exception as e: print('no dmds',e)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,a=plt.subplots(2,1,figsize=(9,7))
for b,c in [('CH4','r'),('CO2','m')]: a[0].plot(wl,obs[b],c); a[0].plot(wl,mod(p,b),c+'--')
for b,cas,c in [('DMS',None,'c'),('DMDS','624920','b')]:
    n,s=inv[b]; a[1].semilogy(1e4/n,s,c); 
    if cas: a[1].semilogy(1e4/n,L.nist(cas,n)*s.max()/3e-19,'k:')
a[1].set_ylim(1e-22,1e-18); plt.savefig(L.R+'plots/cal.png',dpi=80)
