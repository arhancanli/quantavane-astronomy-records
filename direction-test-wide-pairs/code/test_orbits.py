import sys,time,numpy as np,field as fd
from orbits import *
n=8192;X,V,a,e=start(n,5);el=lambda x,v:(.5*(v*v).sum(1)-1/np.sqrt((x*x).sum(1)),np.linalg.norm(np.cross(x,v),axis=1))
E0,L0=el(X,V);t=time.time();o,f,b=evolve(Pot(),X,V);E1,L1=el(o[-1][:,:3],o[-1][:,3:6])
print('NEWTON 200 orbits, 60 steps each:',round(time.time()-t,1),'s; worst |dE/E|, |dL/L| for all, and for e>0.9:',np.abs(E1/E0-1).max(),np.abs(L1/L0-1).max(),np.abs(E1/E0-1)[e>.9].max(),np.abs(L1/L0-1)[e>.9].max())
ls,F,ye=fd.one_body();P=Pot(ls,F);x=np.array([[0,0,.6],[0,0,2.],[0,0,8.],[.6,0,0],[2.,0,0],[8.,0,0],[0,0,300.],[300.,0,0]]);p,A=P(x);r=np.linalg.norm(x,axis=1)
print('ye',ye,'nu_e',fd.nu_rar(ye),'radial pull * r^2 along z .6,2,8 / across .6,2,8 / 300:',(-(A*x).sum(1)*r).round(4),'-phi r',(-p*r).round(4))
h=1e-5;g=[-(P(x+h*np.eye(3)[k])[0]-P(x-h*np.eye(3)[k])[0])/2/h for k in range(3)];print('force against numerical gradient',np.abs(np.array(g).T-A).max())
V=boost(P,X,V);ref=None
for four,ns in ((0,30),(0,60),(0,120),(1,40)):
    t=time.time();o,f,b=evolve(P,X,V,nstep=ns,four=four);k=~b;w=f[k,3];q=e[k]>.9;w1=np.abs(f[k,1]/f[k,0]-1)
    print('QUMOND',('leapfrog','4th order')[four],ns,'steps:',round(time.time()-t,1),'s unbound',b.sum(),'worst energy error at the snapshots pct 50,95,99.9,100',np.percentile(w,[50,95,99.9,100]),'e>.9 median',np.median(w[q]),flush=True)
