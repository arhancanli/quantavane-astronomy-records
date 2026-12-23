"""First program with the control planets added: same Markov chain as in the size test of the rule (rings_keyA.py), the hot giants enter with a ring factor of one."""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); L=H+'/..'; os.chdir(L); sys.path.insert(0,H)
import numpy as np,pandas as pd,rings_keyA as A,ringlib as R,ringfit as F
T=pd.read_csv(sys.argv[1] if len(sys.argv)>1 else 'data/planets.csv'); wq=F.WG.sum(1); sh=A.loga(R.SATURN); c=(T.group=='cool').values
y=np.log(T.radius_RJ.values); se=np.maximum(T.radius_err_rel.values,.02); x=np.log(T.mass_MJ.values); X=np.c_[np.ones(len(T)),x-.7,(x-.7)**2,np.log(T.flux_earth.values/10)]
S=np.where(c[:,None],sh[None,:],0.); o=np.concatenate([A.mcmc(y,X,se,S,wq,n=24000,seed=k) for k in (0,1)]); u=A.show(o,'first program, 60 cool and 52 hot giants'); f=o[:,0]; h=len(f)//2
print('RESULT first program: median %.3f, 95%% upper limit %.3f, chains %.3f %.3f, share above 0.5 %.4f, planets %d %d'%(np.median(f),u,np.percentile(f[:h],95),np.percentile(f[h:],95),(f>.5).mean(),c.sum(),(~c).sum()))
