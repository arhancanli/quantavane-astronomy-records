import sys,os,time; H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/../data/ext/JoJo']
import numpy as np,ringlib as R
from JoJo.models.ring import ring_occultation; from JoJo.models.oblate import ellipse_occultation
rng=np.random.default_rng(1); W=[];W0=[]
for i in range(60):
    k=rng.uniform(.03,.09); b=rng.uniform(0,.9); q=rng.uniform(.05,1); dl=rng.uniform(-np.pi/2,np.pi/2); u1,u2=rng.uniform(.1,.5),rng.uniform(.1,.3); ro=rng.uniform(1.5,3.)
    t=np.linspace(-1.25,1.25,301); x,y=t,np.full(301,b)
    m=R.raw(x,y,k,u1,u2,R.nodes(R.opaque(ro),q,dl)); m0=R.raw(x,y,k,u1,u2)
    c,s=np.cos(dl),np.sin(dl); X=x*c+y*s; Y=-x*s+y*c      # JoJo ring lies along its own x axis, takes |x|,|y| so do it quadrant by quadrant
    j=np.empty(301)
    # ellipse is symmetric in its own axes: |X|,|Y| is exact
    F0=np.pi*(1-u1/3-u2/6); jj=ring_occultation(X,Y,k,k*1.24,k*ro,1-q,u1,u2,1-np.exp(-99/q)); full=ring_occultation(np.array([5.]),np.array([5.]),k,k*1.24,k*ro,1-q,u1,u2)[0]
    p0,_=ellipse_occultation(X,Y,k,k,u1,u2,32); sgn=1 if abs(full)<.1 else -1
    a=jj if sgn==1 else (full-jj); a0=p0 if abs(ellipse_occultation(np.array([5.]),np.array([5.]),k,k,u1,u2,32)[0][0])<.1 else ellipse_occultation(np.array([5.]),np.array([5.]),k,k,u1,u2,32)[0][0]-p0
    sc=m.max()/np.nanmax(np.abs(a)); 
    if i==0: print('scale own/JoJo',sc,'1/F0',1/F0)
    f_=1 if abs(sc-1)<.05 else 1/F0
    W.append((np.nanmax(np.abs(m-np.abs(a)*f_)),np.nanstd(m-np.abs(a)*f_),m.max())); W0.append((np.nanmax(np.abs(m0-np.abs(a0)*f_)),m0.max()))
W=np.array(W);W0=np.array(W0); print('ring: worst abs diff ppm %.1f, median of max %.1f, rms median %.2f, depth median %.0f ppm; worst relative to depth %.5f'%(W[:,0].max()*1e6,np.median(W[:,0])*1e6,np.median(W[:,1])*1e6,np.median(W[:,2])*1e6,(W[:,0]/W[:,2]).max()))
print('bare: worst %.1f ppm, median %.1f, rel %.5f'%(W0[:,0].max()*1e6,np.median(W0[:,0])*1e6,(W0[:,0]/W0[:,1]).max()))
N=R.nodes(R.SATURN,.44,.5); x=np.linspace(-1.2,1.2,241); t0=time.time(); [R.raw(x,x*0+.3,.06,.3,.2,N) for _ in range(100)]; print('ms per curve',(time.time()-t0)*10,'nodes',len(N[0]),'bare nodes',len(R.PL[0])); print('Saturn blocked area at q=.2,.44,.7,1:',[round(R.area(R.nodes(R.SATURN,q,0)),3) for q in (.05,.1,.2,.44,.7,1)])
