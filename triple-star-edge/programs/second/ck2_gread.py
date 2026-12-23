import sys; sys.path.insert(0,sys.argv[1]); from ck2_lib import *
from scipy.optimize import minimize
import glob
X=[]
for g in sys.argv[2].split(','):
    for l in open(D+g+'.out'):
        a=l.split(); t,fac,eo,ei,q,qi=a[0].split('_'); X.append((float(fac),float(eo),float(ei),float(q),float(qi),int(a[1]),float(a[2]),float(a[3]),float(a[4]),float(a[5])))
X=np.array(X); fac,eo,ei,q,qi,fate,t,dE,rm,t10=X.T; N=float(sys.argv[3]); print('runs',len(X),'kept %.2f'%np.mean(fate==0),'energy error kept: median %.0e max %.0e'%(np.median(dE[fate==0]),dE[fate==0].max()),'broken: max %.0e'%dE[fate>0].max())
R=fac*MA01(eo,ei,q); xs={'MA01':np.log10(fac),'V22':np.log10(R/V22(eo,ei,q)),'EK95':np.log10(R/EK95(eo,ei,q,qi))}
def logit(x,y,Z=None):
    def nl(p): z=(x-p[0]-(Z@p[2:] if Z is not None else 0))/np.exp(p[1]); return np.logaddexp(0,-z*(2*y-1)).sum()
    r=minimize(nl,np.r_[-.05,-3,np.zeros(0 if Z is None else Z.shape[1])],method='Nelder-Mead',options=dict(maxiter=6000,xatol=1e-5,fatol=1e-4)); return r.x,r.fun
for h,lab in((100,'kept 100 outer orbits (V22 rule: bound, axes within 10%)'),(1000,'1,000'),(1e4,'10,000'),(1e5,'100,000')):
    if h>N: continue
    y=~((fate>0)&(t<h)); 
    if h==100: y&=~((t10>=0)&(t10<100))
    print(lab,end=': ')
    for k,x in xs.items(): p,l=logit(x,y.astype(float)); print(k,'x50 %.3f width %.3f lnL %.1f right %.2f'%(p[0],np.exp(p[1]),-l,np.mean((x>0)==y)),end=' | ')
    Z=np.array([-np.log10(1-eo),np.log10(1+ei)]).T; nl=lambda p: np.logaddexp(0,-((np.log10(R)-p[0]-Z@p[2:]-.1*np.log10(1+q))/np.exp(p[1]))*(2*y-1)).sum()
    r=min((minimize(nl,[.6,np.log(w0),b,c],method='Nelder-Mead',options=dict(maxiter=8000,xatol=1e-5,fatol=1e-4)) for w0 in(.03,.1) for b in(1.5,2.3) for c in(.3,1.)),key=lambda r:r.fun); print('own law R=%.2f (1-eo)^-%.2f (1+ei)^%.2f (1+q)^0.1 width %.3f lnL %.1f'%(10**r.x[0],r.x[2],r.x[3],np.exp(r.x[1]),-r.fun))
    G=np.random.default_rng(1); bs=[]
    for _ in range(60): b=G.integers(0,len(y),len(y)); bs.append([logit(xs[k_][b],y[b].astype(float))[0][0] for k_ in('MA01','V22')])
    print('   bootstrap errors MA01 %.3f V22 %.3f'%tuple(np.std(bs,0)))
    for a,b in((0,.1),(.1,.2),(.2,.3),(.3,.5),(.5,.65)):
        m=(eo>=a)&(eo<b); p,_=logit(xs['MA01'][m],y[m].astype(float)); print('   eo %.1f-%.1f: MA01 x50 %.3f'%(a,b,p[0]),end=';')
    print()
