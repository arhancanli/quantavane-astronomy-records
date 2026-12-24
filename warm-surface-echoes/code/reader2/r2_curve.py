"""Numbers for the words: own converged limits (40000 catalogues) at every distance, both signs; largest, medians, how many lie within 0.07-0.14; spread of programs."""
import numpy as np,glob,os
E=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'+'map/'; AG=np.array([0,.03,.05,.07,.09,.11,.14,.18,.24,.35]); KG=np.arange(-13,35.01,.5); NT=40000
def limit(T,t):
    c=np.array([np.mean(x<=t) for x in T]); r=np.minimum.accumulate(c/max(c[0],1e-9)); i=np.nonzero(r<=.1)[0][0]; a,b=np.log(max(r[i-1],1e-5)),np.log(max(r[i],1e-5)); return AG[i-1]+(AG[i]-AG[i-1])*(a-np.log(.1))/(a-b)
N=sorted(glob.glob(E+'out/*.npz')); R={}
for fam in('int+','int-'):
    rg=np.random.default_rng(11); ix=[rg.integers(600,size=NT) for _ in N]; B=[np.load(f)[fam].astype(np.float32) for f in N]; t=sum(np.load(f.replace('/out/','/sealed/'))[fam][:,0] for f in N); L=[]
    for j in range(97): L.append(limit(sum(b[j][:,i] for b,i in zip(B,ix)),t[j]))
    L=np.array(L); R[fam]=L; m=L[:53]; w=L[53:]; near=L[24:29]; print('%s Planck %.3f | within a factor 10: %s | 26 powers: max %.3f at k=%g median %.3f min %.3f | above: max %.3f at k=%g'%(fam,L[26],np.round(near,3),m.max(),KG[m.argmax()],np.median(m),m.min(),w.max(),KG[53+w.argmax()]),flush=True)
z=np.genfromtxt(E+'../data/limits.csv',delimiter=',',names=True)
for fam,c in(('int+','inside_plus_limit90'),('int-','inside_minus_limit90')): d=z[c]-R[fam]; print(fam,'lane minus mine: median %.4f, largest %.4f at k=%g'%(np.median(d),d[abs(d).argmax()],KG[abs(d).argmax()]))
print('RESULT curve done')
