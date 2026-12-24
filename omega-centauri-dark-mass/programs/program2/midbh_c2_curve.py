"""Expected curvature on the sky of A, C, D, K for a point mass: M and centre drawn from the referee's fit, distance along the line of sight from f(E)=const for bound stars."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from midbh_c2_fit import *
rng=np.random.default_rng(5); n=4000; M=np.exp(rng.normal(np.log(3.2e4),.12,n)); c=np.c_[rng.normal(-.15,.2,n),rng.normal(.40,.15,n)]; cl=Cluster(66,22.5)
err=dict(A=(8.3,9.8),C=(33.3,12.3),D=(17.7,16.2)); vz=dict(A=(53.1,35.),C=(-84.7,8.2),D=(-42.5,15.7),K=(86.9,15.))
for s in 'ACDK':
    j=np.where(dd.o['ID']==dd.los[s][0])[0][0]; R=np.hypot(dd.x[j]-c[:,0],dd.y[j]-c[:,1])*PC; z=np.geomspace(1e-4,.3,200); r=np.hypot(R[:,None],z); w=0
    for h in np.linspace(-2,2,9): E=dd.v[j]**2/2+(vz[s][0]+h*vz[s][1])**2/2+cl.phi(r)-G*M[:,None]/r; w=w+np.exp(-h*h/2)*np.where(E<0,cl.f0*.5,np.where(E<cl.Et,np.exp(-np.maximum(E,0)/cl.s2)-np.exp(-cl.W0),0))
    p=w*np.gradient(z); ok=p.sum(1)>0; W=p.sum(1)*0+p.max(1)*0+p.sum(1); idx=rng.choice(n,2000,p=W/W.sum()); q=p[idx]/p[idx].sum(1,keepdims=True); iz=(q.cumsum(1)<rng.random(2000)[:,None]).sum(1).clip(0,199); rr=np.hypot(R[idx],z[iz])
    acc=G*M[idx]*R[idx]/rr**3/3.0857e13*3.15576e7/KM*1e3   # 1e-3 mas/yr2
    P=2*np.pi*rr**1.5/np.sqrt(G*M[idx])*.9778e6
    print('star %s: usable draws %.2f ; distance from centre %.0f au (16-84: %.0f-%.0f) ; curvature %.1f (%.1f-%.1f) x1e-3 mas/yr2 ; shift from a straight line 2012 to 2023/2028/2030/2035: %s mas ; circular period at that distance about %.0f yr'%(s,ok.mean(),np.median(rr)*206265,*np.percentile(rr*206265,[16,84]),np.median(acc),*np.percentile(acc,[16,84]),' / '.join('%.2f'%(.5e-3*np.median(acc)*(t-2012)**2) for t in (2023,2028,2030,2035)),np.median(P)))
    if s in err:
        e=np.mean(err[s]); print('    Hubble error now about %.1f: chance of 3 sigma now %.2f ; with errors 2.5 times smaller (JWST GO-8322, 2025+2027+2028) %.2f ; 5 times smaller (one more epoch about 2032, error falls as time squared) %.2f'%(e,(acc>3*e).mean(),(acc>3*e/2.5).mean(),(acc>3*e/5).mean()))
