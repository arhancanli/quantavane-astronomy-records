"""Program 1, second version: how much must stars A and C bend? Point mass, centre and mass weighted by the likelihood (no measured bend used)."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import numpy as np, midbh_second as B
from scipy.stats import norm
ids=B.c['ID'][B.I]; vs=232.99; w1,w2=1/2.7**2,1/6.76**2; mE=(28.9*w1+5.82*w2)/(w1+w2); sE=(w1+w2)**-.5*(28.9-5.82)/np.hypot(2.7,6.76)
S=dict(A=(532867,286.05-vs,35.3),C=(1422379,148.29-vs,8.15),D=(476492,190.53-vs,15.7),F=(476467,-.3,4.),E=(509644,mE,sE)); j={n:int(np.where(ids==s[0])[0][0]) for n,s in S.items()}; los=[(j[n],S[n][1],S[n][2]) for n in S]
P=[]
for M in np.geomspace(2e4,4.2e4,7):
    for cx in np.arange(-1.,.81,.2):
        for cy in np.arange(-.6,1.21,.2): P.append((M,cx,cy,B.lnlike(M,1e-4,2.5e5,68.5,4.96,-.5,-.69,cx,cy,los=los)))
P=np.array(P); W=np.exp(P[:,3]-P[:,3].max()); print('grid',len(P),'mass mean %.3g'%(W@P[:,0]/W.sum()),'centre mean',(W@P[:,1:3]/W.sum()).round(2))
Et=68.5**2/2; s2=Et/4.96; cut=np.exp(-4.96); A0=np.exp(-.69)
def f(E): return np.where(E<0,(1-cut)*A0*(1+np.maximum(-E,0)/s2)**-.5,np.maximum(np.exp(-np.maximum(E,0)/s2)-cut,0))
z=np.concatenate([-np.geomspace(1e-4,40,220)[::-1],np.geomspace(1e-4,40,220)]); dz=np.gradient(z); h=np.linspace(-3.5,3.5,41); gh=np.exp(-h*h/2)
for n,ea in (('A',9.1),('C',22.8)):
    i=j[n]; b=[];ww=[];rr=[]
    for (M,cx,cy,l),q in zip(P,W):
        if q<1e-4: continue
        R=np.hypot(B.X[i]-cx,B.Y[i]-cy)*B.pc; r=np.hypot(R,z); E=B.V[i]**2/2-B.GN*M/r+B.GN*2.5e5*(1/1.85-1/np.hypot(r,1.85)); p=(f(E[:,None]+(S[n][1]+h*S[n][2])**2/2)@gh)*dz; p/=max(p.sum(),1e-300)
        b.append(B.GN*M*R/r**3/3.0857e13*3.15576e7/B.kv*1e3); ww.append(p*q); rr.append(r*206264.8)
    b=np.concatenate(b);ww=np.concatenate(ww);rr=np.concatenate(rr); q=lambda x,t:(lambda o:np.interp(t,np.cumsum(ww[o])/ww.sum(),x[o]))(np.argsort(x)); c=lambda e:float((norm.cdf(b/e-3)*ww).sum()/ww.sum())
    print('star',n,'5 to 95 per cent: %.1f to %.1f'%(q(b,.05),q(b,.95)),'bend median %.1f (16-84: %.1f to %.1f) x1e-3 mas/yr2 ; distance %.0f au (%.0f to %.0f) ; chance of 3 sigma: now %.2f, errors 2.5 times smaller %.2f'%(q(b,.5),q(b,.16),q(b,.84),q(rr,.5),q(rr,.16),q(rr,.84),c(ea),c(ea/2.5)))
print('RESULT bend done')
