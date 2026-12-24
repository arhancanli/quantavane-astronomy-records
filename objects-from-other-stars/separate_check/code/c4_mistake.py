"""Is the 'past' in check2 that of the same simulated asteroid? Correlation, object by object, of the number of days within sight in the two files."""
import sys,numpy as np; B=sys.argv[1]
for f1,f2,lab in (('first_and_second_program/check2/data/neo_%s.npz','first_and_second_program/check2/data/neo_%s_hist.npz','check2'),('third_program/data/n_%s.npz','third_program/data/h_%s.npz','release')):
    for b in (('17_19','19_20','20_21','21_22') if lab=='check2' else ('17','19','20','21')):
        a=np.load(B+'/'+f1%b); h=np.load(B+'/'+f2%b); n=int(a['n']); assert n==int(h['n']); x=np.bincount(a['J'].astype(int),minlength=n).astype(float); y=np.bincount(h['J'].astype(int),minlength=n).astype(float); print(lab,b,'objects',n,'correlation of days in sight, year against past: %.3f'%np.corrcoef(x,y)[0,1],'| never in sight in the past but in sight now: %d of %d'%(((y==0)&(x>0)).sum(),(x>0).sum()))
