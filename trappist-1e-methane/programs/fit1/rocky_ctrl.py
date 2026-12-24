"""Controls of RULE.md: C1 invented CO2 air put into the real light curves of all visits; C2 sixty invented bare data sets, star fitted anew each time."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, rocky_lc as LC, rocky_joint as RJ, rocky_tmpl as TT
nm,t,wl=TT.grid(250); nm=[tuple(q) for q in nm]; B=RJ.basis3(nm,t); O=[[B[1],B[2]],[B[0],B[2]],[B[0],B[1]]]
R=dict(np.load('data/fit_10.npz')); j=RJ.J(R); j.hyper(np.array([j.tv(b) for b in B]).T); a0,s0=j.ampo(B,O)
for k,n in ((0,'CO2 1%, 1 bar'),(1,'CH4 6%, 1.5 bar')):
    e,w=LC.edges(); Ri=LC.fit(LC.VIS,e,w,inj=B[k],verbose=False); ji=RJ.J(Ri); ji.hyper(np.array([ji.tv(b) for b in B]).T); a,s=ji.ampo(B,O); print('C1',n,'put in 1.00, comes back %.3f (error %.2f)'%(a[k]-a0[k],s[k]),'others move',np.round(np.delete(a-a0,k),2),flush=True)
rs=np.random.default_rng(21); L=np.linalg.cholesky(j.cov(j.q)); Z=[]
for i in range(60):
    q=RJ.J(R); q.y=L@rs.normal(size=len(L)); q.y=q.y-np.repeat(q.y.reshape(q.nt,q.nc).mean(1),q.nc); q.hyper(np.array([q.tv(b) for b in B]).T); a,s=q.ampo(B,O); Z.append(a/s)
Z=np.array(Z); print('C2 bare, star refitted: z mean',np.round(Z.mean(0),2),'width',np.round(Z.std(0),2),'for CO2 CH4 H2O'); print('RESULT controls',len(Z))
