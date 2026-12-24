# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# extra, after opening: where do the new events alone put the change of the spins, and how wide are they on both sides
import sys; from gapcore import *
S=[e for e in table(NEW) if e['m1'][0]>=CMIN]; mt=np.arange(28,90,1.); sg=np.geomspace(.01,.6,40); L=np.zeros(len(mt)); W1=np.zeros((2,len(sg))); mu=float(np.mean(N['mu_chi_eff_low'])); s0=10**float(np.mean(N['log_sigma_chi_eff_low'])); g=lambda c,m,s:exp(-.5*((c-m)/s)**2)/s/2.50663
for e in S:
    a=np.load(W_+f"pe/{e['name']}.npz"); m1=np.maximum(a['m1'],a['m2']).astype(float); m2=np.minimum(a['m1'],a['m2']).astype(float); c=a['chi'].astype(float); w=(1+a['z'])**1.1*np.interp(m1,M1,H1)*m2**bm/np.interp(m1,M1,BNm)/lpchi(c,m2/m1); w/=w.sum(); U=(abs(c)<W)/(2*W)+1e-3; B=g(c,mu,s0)+1e-3
    L+=log([(w*np.where(m1>t,U,B)).sum() for t in mt]); d=int(e['m1'][0]>=EDGE); W1[d]+=log([(w*g(c,mu,s)).sum()+1e-12 for s in sg])
p=exp(L-L.max()); p/=p.sum(); print('spin change from new events alone: median %.0f (%.0f to %.0f), peak %.0f'%(*np.interp([.5,.05,.95],np.cumsum(p),mt),mt[np.argmax(p)]))
for d,n in ((0,'28 to 44'),(1,'44 and more')): q=exp(W1[d]-W1[d].max()); q/=q.sum(); print(n,'spread of the spins (bell width) %.3f (%.3f to %.3f)'%tuple(np.interp([.5,.05,.95],np.cumsum(q),sg)),'claim','0.08' if d==0 else '0.27')
f=np.linspace(0,1,51)
for cats,n in ((('GWTC-5.0','GWTC-6.0'),'new'),):
    Lh=np.zeros(51); Ll=np.zeros(51)
    for e in S:
        a=np.load(W_+f"pe/{e['name']}.npz"); m1=np.maximum(a['m1'],a['m2']).astype(float); m2=np.minimum(a['m1'],a['m2']).astype(float); c=a['chi'].astype(float); w=(1+a['z'])**1.1*np.interp(m1,M1,H1)*m2**bm/np.interp(m1,M1,BNm)/lpchi(c,m2/m1); w/=w.sum(); U=(w*(abs(c)<W)/(2*W)).sum(); B=(w*g(c,mu,s0)).sum(); v=log(f*U+(1-f)*B+1e-12)
        if e['m1'][0]>=EDGE: Lh+=v
        else: Ll+=v
    for q,t in ((Lh,'44 and more'),(Ll,'28 to 44')): p=exp(q-q.max()); p/=p.sum(); print('share of wide (second-generation) spins,',t,': %.2f (%.2f to %.2f)'%tuple(np.interp([.5,.05,.95],np.cumsum(p),f)),'ln L(all wide)-max %.1f'%(q[-1]-q.max()))
