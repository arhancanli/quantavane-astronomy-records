"""Spread of the stacked limit with the random choice of 4000 catalogues, and with the 600 noise stretches (bootstrap)."""
import numpy as np,os,glob,importlib.util as U
E=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'+'map/'; AG=np.array([0,.03,.05,.07,.09,.11,.14,.18,.24,.35]); KG=np.arange(-13,35.01,.5); J=[26,36,80]
def limit(T,t):
    c=np.array([np.mean(x<=t) for x in T]); r=c/max(c[0],1e-9); i=np.nonzero(r<=.1)[0]
    if not len(i): return .35
    i=i[0]; a,b=np.log(max(r[i-1],1e-5)),np.log(max(r[i],1e-5)); return AG[i-1]+(AG[i]-AG[i-1])*(a-np.log(.1))/(a-b)
N=sorted(glob.glob(E+'out/*.npz'))
for fam in('int+','int-'):
    B=np.array([np.load(f)[fam][J] for f in N]).astype(np.float32); t=np.array([np.load(f.replace('/out/','/sealed/'))[fam][J,0] for f in N]).sum(0); rg=np.random.default_rng(3)
    for j,k in enumerate(('Planck','k=5','k=27')):
        a=[limit(sum(B[e,j][:,rg.integers(600,size=4000)] for e in range(len(N))),t[j]) for _ in range(60)]; b=[]
        for _ in range(25):
            T=0
            for e in range(len(N)): T=T+B[e,j][:,rg.integers(600,size=600)[rg.integers(600,size=16000)]]
            b.append(limit(T,t[j]))
        print('%s %-7s 60 sets of 4000 catalogues: median %.3f, 16-84%% %.3f-%.3f, range %.3f-%.3f | noise stretches resampled: median %.3f, 16-84%% %.3f-%.3f'%(fam,k,np.median(a),*np.percentile(a,[16,84]),min(a),max(a),np.median(b),*np.percentile(b,[16,84])),flush=True)
print('RESULT seeds done')
