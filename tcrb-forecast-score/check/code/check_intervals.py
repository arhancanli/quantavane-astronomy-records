import importlib.util,sys,numpy as np
from scipy.stats import kstest
sys.argv=['x','none']; sp=importlib.util.spec_from_file_location('tr',__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'check_main.py')); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
for mod in ('ig','wb'):
    for lab,ks in (('all',list(m.E)),('Galactic',m.GAL)):
        u=[]
        for k in ks:
            v=m.E[k][0]
            for i in range(1,len(v)): u.append(1-m.Next(v[:i],[m.E[j][0] for j in ks if j!=k],mod).sf(v[i]))
        u=np.array(u); print(mod,lab,'n',len(u),'KS p %.2f'%kstest(u,'uniform').pvalue,'middle 68: %.2f, middle 95: %.2f'%(np.mean((u>.16)&(u<.84)),np.mean((u>.025)&(u<.975))))
