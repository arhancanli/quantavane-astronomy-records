# lower edge and width of the zone in the fit with a zone to all 303 events released by the LVK (doi 10.5281/zenodo.25102420, file m2gap_BP2P_VarCut1.h5); result in logs/lvk_gap_fit.log. usage: python lvk_gap.py
import os,sys; _h=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(_h)); import h5py,numpy as np; from fetch import Remote
f=h5py.File(Remote('https://zenodo.org/records/25102420/files/m2gap_BP2P_VarCut1.h5'),'r'); d=f['posterior']['hyperparameter_samples']; h=[x.decode() if isinstance(x,bytes) else str(x) for x in f.attrs['hyperparameters']]; x=np.asarray(d[0] if d.ndim==3 else d[()])
for k in ('gap_low','gap_width'): print(k,*np.round(np.percentile(x[:,h.index(k)],[5,50,95]),2),len(x))
