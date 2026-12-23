"""Batches of random orbits -> tables of (separation, geometry, speed, velocity direction).  usage: simulate.py NAME first last [orbits]
NAME: main | newton | simple | odd | step120 | wide60 | births: su (f(e)~e^1.5) fl (flat) qu (no local speed-up) turn (field turns once in 220 Myr) mix (fully mixed)
      | two_q1 two_q05 (complete two-body force, equal masses and mass ratio 1/2)"""
import sys,os,time,numpy as np,field as fd
from orbits import *
O=os.path.join(H,'..','out')
UB=np.geomspace(.1,14,16);SB=np.linspace(0,1,6);LV=np.linspace(-3.5,1.2,95);XB=np.linspace(-3.5,1.2,48)
def pot_of(nm):
    if nm=='newton': return Pot()
    if nm=='simple': return Pot(*fd.one_body(fd.nu_simple)[:2])
    if nm=='odd': return Pot(*fd.one_body(ls=tuple(range(9)))[:2])
    if nm[:3]=='two': return Pot(*fd.join(dict(np.load(os.path.join(O,nm+'.npz')))))
    return Pot(*fd.one_body()[:2])
def sky(S,W,rng):
    """one random line of sight for each snapshot; e1 = projected field"""
    k=rng.normal(size=(len(S),3));k/=np.linalg.norm(k,axis=1)[:,None];sb=np.maximum(1-k[:,2]**2,1e-12);e1=-k*k[:,2:3];e1[:,2]+=1;e1/=np.sqrt(sb)[:,None];e2=np.cross(k,e1)
    a,b=(S[:,:3]*e1).sum(1),(S[:,:3]*e2).sum(1);c,d=(S[:,3:6]*e1).sum(1),(S[:,3:6]*e2).sum(1);s=np.hypot(a,b);return s,sb,np.arctan2(b,a),np.arctan2(d,c),np.log(np.hypot(c,d)*np.sqrt(s)),W
def fold(f,h):
    f=f%np.pi;h=h%np.pi;r=f>np.pi/2;return np.where(r,np.pi-f,f),np.where(r,(np.pi-h)%np.pi,h)
def mixed(pot,n,rng,p=2.1):
    m=n*8;R=np.exp(rng.uniform(np.log(.05),np.log(60),m));d=rng.normal(size=(m,3));d/=np.linalg.norm(d,axis=1)[:,None];ph=pot(d*R[:,None])[0];w=(-ph)**(p+1.5)*R**3
    k=rng.choice(m,n,p=w/w.sum());q=rng.beta(1.5,p+1,n);v=rng.normal(size=(n,3));v/=np.linalg.norm(v,axis=1)[:,None];return (d*R[:,None])[k],v*np.sqrt(-2*q*ph[k])[:,None]
def batch(nm,b,n):
    pot=pot_of(nm);rng=np.random.default_rng(9000+b);al={'su':1.5,'fl':0.}.get(nm,1.);X,V,a,e=start(n,100+b,al,a1=60. if nm=='wide60' else 14.);wa=a**-.6;wa/=wa.mean();info=np.zeros((1,4));keep=24
    if nm=='newton': o=[np.concatenate([*start(n,5000+100*b+j,al)[:2]],1) for j in range(keep)];w=[(lambda q:q/q.mean())(np.sqrt(1)*start(n,5000+100*b+j,al)[2]**-.6) for j in range(keep)]
    elif nm=='mix': o=[np.concatenate(mixed(pot,n,rng),1) for j in range(keep)];w=[np.ones(n)]*keep
    else:
        if nm!='qu': V=boost(pot,X,V)
        S,info,bad=evolve(pot,X,V,norb=150,nstep=120 if nm=='step120' else 60,om=.0029 if nm=='turn' else 0.,seed=b);o=[s[:,:6] for s in S];w=[s[:,6]*wa for s in S]
    h=j=0;R=[]
    for s,q in zip(o,w):
        for l in range(4):
            u,sb,f,g,x,W=sky(s,q,rng);F,G=fold(f,g);h=h+np.histogramdd(np.stack([u,sb,F/(np.pi/2),x],1),bins=[UB,SB,np.linspace(0,1,9),LV],weights=W)[0]
            j=j+np.histogramdd(np.stack([u,sb,F,G,x],1),bins=[UB,SB,np.linspace(0,np.pi/2,7),np.linspace(0,np.pi,13),XB],weights=W)[0]
            if l<2: k=W>0;R.append(np.array([u,np.exp(x),.5*sb*np.cos(2*f),sb*np.cos(2*g),np.cos(2*(g-f)),sb,W])[:,k].astype('f4'))
    return h.astype('f4'),j.astype('f4'),nscore(np.concatenate(R,1)),info
# second definition of the two template functions (normal scores), in eight wide bins of separation: columns speed d, direction e, <cos 2psi>, alignment h
E8=np.array([.12,.3,.5,.8,1.3,2.,3.2,6.,14.])
def nscore(S,vmax=2.,vmin=.05):
    from scipy.stats import norm
    s,vt,T,Tv,c2,sb,W=S.astype(float);out=[]
    for a,b in zip(E8[:-1],E8[1:]):
        k=(s>a)&(s<b)&(vt<vmax)&(vt>vmin);x,w,t,q=np.log(vt[k]),W[k],T[k],sb[k];o=np.argsort(x);xs=x[o];C=np.cumsum(w[o]);C/=C[-1];z=np.empty_like(x);z[o]=norm.ppf(np.clip(C-.5*w[o]/w.sum(),1e-6,1-1e-6))
        zz=norm.ppf(np.clip(np.interp(xs+.06,xs,C),1e-5,1-1e-5))-norm.ppf(np.clip(np.interp(xs-.06,xs,C),1e-5,1-1e-5));m=(C>.005)&(C<.995);r=(zz[m]*w[o][m]).sum()/w[o][m].sum()/.12
        c=(w*c2[k]).sum()/w.sum();out.append(((w*z*t).sum()/(w*t*t).sum()/r,(w*q*(Tv[k]-2*c*t)).sum()/(w*q*q).sum(),c,(w*2*t*q).sum()/(w*q*q).sum()))
    return np.array(out)
if __name__=='__main__':
    nm,a,b=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]);n=int(sys.argv[4]) if len(sys.argv)>4 else 32768
    for i in range(a,b):
        f=os.path.join(O,f'sim_{nm}_{i}.npz')
        if os.path.exists(f): continue
        t=time.time();h,j,r,info=batch(nm,i,n);np.savez_compressed(f,h=h,j=j,r=r,err=np.percentile(info[:,3],[50,95,99.9]));print(nm,i,round(time.time()-t),'s energy err 50,95,99.9%',np.percentile(info[:,3],[50,95,99.9]).round(5),'d',r[3:,0].round(3),'e',r[3:,1].round(3),flush=True)
