# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# edge of the lighter mass and mass of the spin change from the NEW events alone, own program, flat priors
import sys; from pop import *
rng=np.random.default_rng(1); T=events(NEWC); I=Inj(1396417050,9e9); C=Cond(I); kd,d=load('nogap',40)
h=np.mean([ (lambda L:np.interp(C.g1,GR,L[0]/np.maximum(normtab(L[1],L[2]),1e-30))*C.nt(L[1],L[2]))(laws(kd,d,k)) for k in range(40)],0)
def q3(p,g): p=p/p.sum(); return np.interp([.5,.05,.95],np.cumsum(p)-p/2,g)   # grid values are the middle of their steps
KEEP={}
for thr in (28,44):
    D=Dat([samples(n,p,rng,4000)[:3] for n,p,c in T if p['mass_1_source']['best']>=thr]); E=np.arange(30,96,1.); P=[(e,k) for e in E for k in range(24)]; dd={k:v[[j for _,j in P]] for k,v in d.items()}; dd['gap_low']=np.array([e for e,_ in P]); dd['gap_width']=113.-dd['gap_low']; S,_=scoreC('one',dd,range(len(P)),D,C,h); L=S.reshape(len(E),24); p=np.exp(L-L.max()).mean(1); KEEP[f'edge{thr}']=p/p.sum(); KEEP['E']=E; print('edge, events >=',thr,'%.0f (%.0f to %.0f)'%tuple(q3(p,E)))
    M0=np.arange(30,96,3.); SS=np.array([1.,2,4,6,8,12,16,24,40]); P=[(a,b,k) for a in M0 for b in SS for k in range(5)]; dd={k:v[[j for *_,j in P]] for k,v in d.items()}; dd['fall_m']=np.array([x[0] for x in P]); dd['fall_s']=np.array([x[1] for x in P]); S,_=scoreC('one',dd,range(len(P)),D,C,h); L=S.reshape(len(M0),len(SS),5); p=np.exp(L-L.max()).mean(2); print('  smooth fall from new alone: half-way %.0f (%.0f to %.0f), power %.0f (%.0f to %.0f)'%(*q3(p.sum(1),M0),*q3(p.sum(0),SS)))
u=rng.uniform(0,.99,(2,1000000))*rng.uniform(-1,1,(2,1000000)); CB=np.linspace(-1,1,101); PC=np.stack([np.histogram((u[0]+q*u[1])/(1+q),CB,density=True)[0] for q in np.linspace(.05,1,20)])
f1=np.interp; X=[]
for n,p,c in T:
    if p['mass_1_source']['best']<28: continue
    m1,m2,z,ch,_=samples(n,p,rng,1200); q=np.clip(m2/m1,.05,1); i=np.clip(np.round((q-.05)/.05).astype(int),0,19); j=np.clip(((ch+1)/.02).astype(int),0,99); w=(1+z)**1.1*m1**-3.*m2**1.2/m1**2.2/np.maximum(PC[i,j],.01)*(m2<=m1); X.append((m1,ch,w/w.sum()))
t=np.arange(28,81,1.); G=np.linspace(-1,1,401)
for SL in (0.,1.6):
    NU=np.trapezoid(((abs(G)<.47)/.94+1e-3)*np.exp(SL*G),G); L=np.zeros((len(t),9,9))
    for a,mu in enumerate(np.linspace(-.05,.11,9)):
        for b,s in enumerate(np.geomspace(.03,.2,9)):
            for m1,ch,w in X:
                B=np.exp(-.5*((ch-mu)/s)**2)/s/2.50663+1e-3; B=B/np.exp(SL*mu+SL*SL*s*s/2); U=((abs(ch)<.47)/.94+1e-3)/NU; o=np.argsort(m1); cu=np.cumsum((w*U)[o]); cb=np.cumsum((w*B)[o]); k=np.searchsorted(m1[o],t); L[:,a,b]+=np.log(np.where(k>0,cb[np.maximum(k-1,0)],0)+cu[-1]-np.where(k>0,cu[np.maximum(k-1,0)],0))
    p=np.exp(L-L.max()).mean((1,2)); KEEP[f'spin{SL}']=p/p.sum(); KEEP['t']=t; print('spin change from new alone, sensitivity slope',SL,': %.0f (%.0f to %.0f)'%tuple(q3(p,t)))
np.savez(S_+'edge.npz',**KEEP); print('RESULT edge done')
