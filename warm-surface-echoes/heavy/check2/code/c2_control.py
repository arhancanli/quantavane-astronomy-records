# referee: where does the Bayes factor of GW190521 go? lane's own likelihoods per sample and distance (sealed/GW190521.npz), read again
import numpy as np
from scipy.stats import gaussian_kde
z=np.load('../sealed/GW190521.npz'); L=z['LJK'].astype(float); t=z['t']; KL=np.arange(-13,13.01,.2); k0=abs(KL).argmin(); q=np.load('../post/GW190521_x.npz'); i=np.random.default_rng(3).permutation(len(q['mass_1']))[:len(L)]; M=q['final_mass'][i]; a=np.minimum(q['final_spin'][i],.98)
print('samples',L.shape,'Planck delay of the samples: 5/50/95 per cent %.2f %.2f %.2f s'%tuple(np.percentile(t[:,k0],[5,50,95]))); e=np.exp(L); print('B distance free %.2f, at Planck %.2f; largest single likelihood ratio (A averaged) %.1f; error of the mean over samples: %.2f / %.2f'%(e.mean(),e[:,k0].mean(),e.max(),e.mean(1).std()/len(e)**.5,e[:,k0].std()/len(e)**.5))
for lo,hi in ((.6,.9),(.9,1.1),(1.1,1.2),(1.2,1.25),(1.25,1.3),(1.3,1.4),(1.4,1.8)): m=(t>=lo)&(t<hi); print('  first echo %.2f-%.2f s: mean likelihood ratio %.2f, share of the prior %.2f (at the Planck length %.2f)'%(lo,hi,e[m].mean(),m.mean(),m[:,k0].mean()))
kd=gaussian_kde(np.array([M/20,a/.1])); w=np.exp(-.5*((M-259)/17)**2-.5*((a-.72)/.065)**2)/kd(np.array([M/20,a/.1])); w/=w.sum(); print('weighted to mass 259+-17 and spin 0.72+-0.065 (NRSur7dq4 of the discovery paper), effective samples %.0f: B distance free %.2f, at Planck %.2f'%(1/np.sum(w*w),(w*e.mean(1)).sum(),(w*e[:,k0]).sum()))
for lo,hi in ((.4,.55),(.55,.65),(.65,.75),(.75,.98)): m=(a>=lo)&(a<hi); print('  spin %.2f-%.2f (%d): B free %.2f, Planck %.2f'%(lo,hi,m.sum(),e[m].mean(),e[m][:,k0].mean()))
m=q['mass_2'][i]>=50; print('mass_2>=50 (%d): B free %.2f, Planck %.2f'%(m.sum(),e[m].mean(),e[m][:,k0].mean()))
