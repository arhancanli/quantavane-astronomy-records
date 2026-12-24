import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import numpy as np, midbh_second as B, time
t0=time.time(); ids=B.c['ID'][B.I].copy(); vs=232.99; w1,w2=1/2.7**2,1/6.76**2; mE=(28.9*w1+5.82*w2)/(w1+w2); sE=(w1+w2)**-.5*(28.9-5.82)/np.hypot(2.7,6.76)
S=[('A',532867,286.05-vs,35.3),('C',1422379,148.29-vs,8.15),('D',476492,190.53-vs,15.7),('F',476467,-.3,4.),('E',509644,mE,sE)]; X,Y,V,EE=B.X,B.Y,B.V,B.EE
for out in 'CADFE':
    k=ids!=[s[1] for s in S if s[0]==out][0]; B.X,B.Y,B.V,B.EE=X[k],Y[k],V[k],EE[k]; j=ids[k]; los=[(int(np.where(j==s[1])[0][0]),s[2],s[3]) for s in S if s[0]!=out]
    r=[B.prof(3e4 if a<.05 else 5e4,a,2.5e5,los,x0=(66.,5.5,-.4,-.5,-.3,.2)) for a in (1e-4,.02,.03,.1,.2)]; m=max(x[0] for x in r); print('without',out,'M(point) %.3g ; 2dlnL at a = point, .02, .03, .1, .2:'%np.exp(r[0][1][6]),[round(2*(m-x[0]),1) for x in r],'%.0f s'%(time.time()-t0),flush=True)
print('RESULT loo done')
