"""How the joint number moves with the way the three planets were picked. Input: the three chances of programs A and C."""
import numpy as np,sys
from scipy.stats import chi2,norm
rng=np.random.default_rng(2); fi=lambda P:chi2.sf(-2*np.log(P).sum(),2*len(P)); s=lambda p:'%.1f'%norm.isf(p)
def go(n,P):
    P=np.array(P); pr=np.log(P).sum(); o='%-26s %s | three as a class chosen before: %.5f (%s)'%(n,P,fi(P),s(fi(P)))
    for N in(6,10):
        u=np.sort(rng.random((600000,N)),1)[:,:3]; q=(np.log(u).sum(1)<=pr).mean(); o+=' | best three of %d %.4f (%s)'%(N,q,s(q))
    o+=' | three more unpublished with p=0.5: %.4f | seven others at 0.5: %.4f'%(fi(np.r_[P,[.5]*3]),fi(np.r_[P,[.5]*7])); print(o)
if __name__=='__main__':
    go('program A',[.008,.09,.005]); go('program C',[.0038,.0407,.0002]); go('program A, errors x1.2 (0.019)',[.045,.23,.03]) if 0 else None
