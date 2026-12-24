from r5_data import *; D,T,k=setup(); x=D['p1']; f=D['full']
rng=np.random.default_rng(1)
sp=f&(x>-36)&(x<-26.5)&(D['d']>.62)&(D['d']<1.85); off=f&(x>-36.5)&(x<-26)&((D['d']>2.35)|(D['d']<-1.35)); print('spur box, NO cut on motion: stars',sp.sum(),' off-stream',off.sum())
# area ratio measured with stars far from the stream in motion
far=lambda s: s&((np.abs(D['a'])>2.)|(np.abs(D['b'])>1.5)); q=far(sp).sum()/far(off).sum(); print('area ratio from stars with other motions %.3f'%q)
# 1. excess map in 0.25 x 0.25 cells
E1=np.arange(-2.125,6.2,.25); E2=np.arange(-1.625,3.2,.25); A=np.histogram2d(D['a'][sp],D['b'][sp],[E1,E2])[0]; B=np.histogram2d(D['a'][off],D['b'][off],[E1,E2])[0]
from scipy.ndimage import uniform_filter; Bs=uniform_filter(B,5)*q; Z=(A-Bs)/np.sqrt(np.maximum(Bs,.3)); i=np.dstack(np.unravel_index(np.argsort(-Z.ravel())[:5],Z.shape))[0]; print('five strongest cells (centre along, across, stars, expected):',[(round(E1[a]+.125,2),round(E2[b]+.125,2),int(A[a,b]),round(float(Bs[a,b]),2)) for a,b in i])
# 2. counts around zero and around the printed places
def cnt(c1,c2,r1=.2,r2=.15): 
    u=lambda s: (np.abs(D['a']-c1)<np.hypot(r1,1.5*np.sqrt(D['v1'])))&(np.abs(D['b']-c2)<np.hypot(r2,1.5*np.sqrt(D['v2'])))&s
    w=lambda s: sum(((np.abs(D['a'][s]-c1-i*.45)<np.hypot(r1,1.5*np.sqrt(D['v1'][s])))&(np.abs(D['b'][s]-c2-j*.45)<np.hypot(r2,1.5*np.sqrt(D['v2'][s])))).sum() for i in(-1,0,1) for j in(-1,0,1))/9*q
    return u(sp).sum(),round(w(off),1)
for n,c in dict(zero=(0,0),A=(.46,.08),B=(.33,.08),C=(.48,.13),mirror=(-.46,-.08),up=(0,.3),down=(0,-.3)).items(): print(n,c,'stars, expected background',cnt(*c))
# 3. mixture with a free centre, wide window, background = smoothed off-stream density
from scipy.stats import gaussian_kde
W=(np.abs(D['a'])<2.2)&(np.abs(D['b'])<1.6); kd=gaussian_kde(np.array([D['a'][off],D['b'][off]]),.25); g1=np.linspace(-2.2,2.2,60); g2=np.linspace(-1.6,1.6,50); nm=kd(np.array(np.meshgrid(g1,g2)).reshape(2,-1)).mean()*4.4*3.2
def nl(p,s,bg):
    a,b,l1,l2,lf=p; F=1/(1+np.exp(-lf)); s1,s2=np.exp(l1),np.exp(l2); A,B,Cc=D['v1'][s]+s1**2,D['v2'][s]+s2**2,D['c'][s]; de=A*B-Cc**2; u,v=D['a'][s]-a,D['b'][s]-b; G=np.exp(-.5*(B*u*u-2*Cc*u*v+A*v*v)/de)/2/np.pi/np.sqrt(de)
    return -np.log(F*G+(1-F)*bg).sum()+.5*((l1-np.log(.08))/.7)**2+.5*((l2-np.log(.05))/.7)**2
def fit(s,starts=((0,0),(.45,.1),(-.4,0),(1,.4),(-1,-.5),(.1,.4)),fix=None):
    bg=kd(np.array([D['a'][s],D['b'][s]]))/nm; best=None
    for st in starts:
        z=[np.log(.08),np.log(.05),-1.]; r=minimize(nl,[*st,*z],args=(s,bg),method='Nelder-Mead',options=dict(maxiter=6000,maxfev=6000,xatol=1e-4,fatol=1e-4)) if fix is None else minimize(lambda y:nl([*fix,*y],s,bg),z,method='Nelder-Mead',options=dict(maxiter=3000,xatol=1e-4,fatol=1e-4))
        if best is None or r.fun<best.fun: best=r
    return best
def show(s,t,nb=60):
    s=np.where(s&W)[0]; r=fit(s); F=1/(1+np.exp(-r.x[4])); z=[]
    for _ in range(nb): j=rng.choice(s,len(s)); z.append(fit(j,((r.x[0],r.x[1]),)).x[:2])
    z=np.array(z); e=1.48*np.median(np.abs(z-np.median(z,0)),0); print('%-34s n=%3d stream stars %.1f  along %+.3f +- %.3f  across %+.3f +- %.3f  own scatter %.3f %.3f'%(t,len(s),F*len(s),r.x[0],e[0],r.x[1],e[1],*np.exp(r.x[2:4])),flush=True); return s,r
if __name__=='__main__':
    s,r=show(sp,'clean spur d 0.62..1.85'); 
    for n,c in dict(zero=(0,0),A33=(.46,.08),B33=(.33,.08),C33=(.48,.13)).items(): print('  lnL loss at',n,round(fit(s,((0,0),),c).fun-r.fun,1))
    show(sp&(x<-33),'phi1<-33'); show(sp&(x>-33)&(x<-30),'-33..-30'); show(sp&(x>-30),'-30..-26.5'); show(sp&(D['G']<19.3),'G<19.3'); show(sp&(D['G']>=19.3),'G>=19.3'); show(f&(x>-36)&(x<-26.5)&(D['d']>.75)&(D['d']<1.85),'d>0.75')
    on=lambda a,b: (np.abs(D['d'])<.3)&(x>a)&(x<b)&W; show(on(-35,-27),'main stream itself, same phi1')
