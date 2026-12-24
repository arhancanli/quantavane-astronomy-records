"""Weight of GW241127 (glitch in Livingston named by the LVK) in the stacked limits."""
import numpy as np,glob,os
E=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'+'map/'; AG=np.array([0,.03,.05,.07,.09,.11,.14,.18,.24,.35]); KG=np.arange(-13,35.01,.5)
def limit(T,t):
    c=np.array([np.mean(x<=t) for x in T]); r=np.minimum.accumulate(c/max(c[0],1e-9)); i=np.nonzero(r<=.1)[0][0]; a,b=np.log(max(r[i-1],1e-5)),np.log(max(r[i],1e-5)); return AG[i-1]+(AG[i]-AG[i-1])*(a-np.log(.1))/(a-b)
N=[f for f in sorted(glob.glob(E+'out/*.npz')) if 'GW241127' not in f]
for fam in('int+','int-'):
    rg=np.random.default_rng(2); ix=[rg.integers(600,size=40000) for _ in N]; B=[np.load(f)[fam].astype(np.float32) for f in N]; t=sum(np.load(f.replace('/out/','/sealed/'))[fam][:,0] for f in N); L=np.array([limit(sum(b[j][:,i] for b,i in zip(B,ix)),t[j]) for j in range(97)])
    print('%s without GW241127: Planck %.3f, 26 powers max %.3f at k=%g median %.3f, above max %.3f'%(fam,L[26],L[:53].max(),KG[L[:53].argmax()],np.median(L[:53]),L[53:].max()))
print('RESULT no241127 done')
