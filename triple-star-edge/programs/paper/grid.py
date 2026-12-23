"""Share of flat triples kept, against the distance from the 2001 limit. args: folder of the second program, work folder, table folder"""
import sys,json; W,OUT=sys.argv[2],sys.argv[3]; sys.argv=sys.argv[:2]; sys.path.insert(0,sys.argv[1]); from ck2_lib import *
from scipy.optimize import minimize
X=[]
for g in('gA1','gC'):
    for l in open(D+g+'.out'):
        a=l.split(); t,fac,eo,ei,q,qi=a[0].split('_'); X.append((float(fac),float(eo),float(ei),float(q),float(qi),int(a[1]),float(a[2]),float(a[3]),float(a[5])))
X=np.array(X); fac,eo,ei,q,qi,fate,t,dE,t10=X.T; x=np.log10(fac); R=fac*MA01(eo,ei,q); xv=np.log10(R/V22(eo,ei,q)); xe=np.log10(R/EK95(eo,ei,q,qi))
def logit(x,y):
    nl=lambda p:np.logaddexp(0,-(x-p[0])/np.exp(p[1])*(2*y-1)).sum(); r=min((minimize(nl,[a,b],method='Nelder-Mead',options=dict(maxiter=4000,xatol=1e-5,fatol=1e-4)) for a in(-.08,0,.06) for b in(-4.,-3.)),key=lambda r:r.fun); return r.x[0],np.exp(r.x[1]),r.fun
F=dict(n=len(X),kept=int((fate==0).sum()),dE_kept=float(dE[fate==0].max()),dE_all=float(dE.max()),eo_max=float(eo.max())); rng=np.random.default_rng(1)
for h in(100,1000,10000):
    y=~((fate>0)&(t<h)); 
    if h==100: y&=~((t10>=0)&(t10<100))
    y=y.astype(float); 
    for nm,z in(('MA01',x),('V22',xv),('EK95',xe)):
        p=logit(z,y); b=[]
        for _ in range(100): k=rng.integers(0,len(y),len(y)); b.append(logit(z[k],y[k])[0])
        F['%d_%s'%(h,nm)]=[p[0],float(np.std(b)),p[1]]
    if h>=1000:
        o=[]
        for a,c in((0,.1),(.1,.2),(.2,.3),(.3,.5),(.5,.65)):
            m=(eo>=a)&(eo<c); p=logit(x[m],y[m]); b=[]
            for _ in range(60): k=rng.choice(np.where(m)[0],m.sum()); b.append(logit(x[k],y[k])[0])
            o.append((a,c,int(m.sum()),p[0],float(np.std(b))))
        F['bins_%d'%h]=o
    Z=np.array([-np.log10(1-eo),np.log10(1+ei)]).T; nl=lambda p:np.logaddexp(0,-((np.log10(R)-p[0]-Z@p[2:]-.1*np.log10(1+q))/np.exp(p[1]))*(2*y-1)).sum(); r=min((minimize(nl,[.6,np.log(w0),b0,c0],method='Nelder-Mead',options=dict(maxiter=8000,xatol=1e-5,fatol=1e-4)) for w0 in(.03,.1) for b0 in(1.5,2.3) for c0 in(.3,1.)),key=lambda r:r.fun); F['law_%d'%h]=[10**r.x[0],r.x[2],r.x[3]]
# slope of the 2001 formula written as one power of 1/(1-e)
e=np.linspace(0,.5,101); F['MA01_as_power_0_05']=float(np.polyfit(-np.log10(1-e),np.log10(MA01(e,0,.35)),1)[0]); e=np.linspace(0,.65,131); F['MA01_as_power_0_065']=float(np.polyfit(-np.log10(1-e),np.log10(MA01(e,0,.35)),1)[0])
json.dump(F,open(W+'/grid.json','w'),indent=1); np.savez(W+'/grid.npz',x=x,fate=fate,t=t,t10=t10,eo=eo)
w=csv.writer(open(OUT+'/integrations_flat.csv','w')); w.writerow('ratio_over_MA01 e_out e_in mass_ratio_outer mass_ratio_inner end life_outer_orbits first_10percent_change_outer_orbits energy_error'.split())
for r in X: w.writerow(['%.4f'%r[0],r[1],r[2],r[3],r[4],{0:'kept 10000 orbits',1:'outer star lost',2:'inner pair broken or exchanged',3:'orbit changed for good',4:'contact',5:'stopped'}[int(r[5])],r[6],'' if r[8]<0 else r[8],r[7]])
print(json.dumps(F)[:2500])
