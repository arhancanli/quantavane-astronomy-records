"""why 8 sigma and 4 sigma? the first program's model on the second program's visits, and the second's template on the first's"""
import os,sys; O=os.path.expanduser('DATA/'); exec(open(O+'fit.py').read().split("if __name__=='__main__'")[0])
g={}; exec(open(O+'second.py').read().split("T0=(3094")[0],g); V=g['visits']('star.csv'); V2=g['visits']('star.csv',False)
for nm,W in (('eclipses cut out',V),('eclipses kept, modelled',V2)):
    M,_=model(W[:,0]); y=W[:,1]-(1.09*J.tem(J.ph(W[:,0])) if W is V2 else 0); w=1/W[:,2]**2; o=M>-3e-4; y=y-(y[o]*w[o]).sum()/w[o].sum(); A=(y*M*w).sum()/(M*M*w).sum(); print(nm,'visits',len(W),'in dip',(M<-.005).sum(),'A %.2f+-%.2f'%(A,1/(M*M*w).sum()**.5),'%.1f sigma'%(A*(M*M*w).sum()**.5))
    for a,m in zip(W[M<-.005],M[M<-.005]): print('    %.3f %+.4f+-%.4f model %+.4f'%(a[0],a[1],a[2],m))
