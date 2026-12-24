# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# the two laws as plain numbers: chance of the lighter mass given the heavier one, mean over the released fits, each draw weighted by how well it describes the 42 new heavy pairs; and which share of the next pairs should have a lighter hole above a given mass (before measurement errors)
import csv; from pop import *
ND=4000; I=Inj(1396417050,9e9); C=Cond(I); kd,d=load('nogap',40); h=np.mean([ (lambda L:np.interp(C.g1,GR,L[0]/np.maximum(normtab(L[1],L[2]),1e-30))*C.nt(L[1],L[2]))(laws(kd,d,k)) for k in range(40)],0); m2=np.exp(C.lm2); g1=np.exp(C.g1); hv=g1>=44; O={}; rng=np.random.default_rng(1); D=Dat([samples(n,p,rng,4000)[:3] for n,p,c in events(NEWC) if p['mass_1_source']['best']>=44])
def q3(v,w): o=np.argsort(v); return np.interp([.5,.05,.95],np.cumsum(w[o])/w.sum(),v[o])
for n in ('gap','pairing','nogap'):
    kd,d=load(n,ND); S=scoreC(kd,d,range(ND),D,C,h)[0]; w=np.exp(S-S.max()); w/=w.sum(); T=0; s=[]
    for k in range(ND):
        f1,f2,g,pr=laws(kd,d,k); y=(f2[C.sub]*((m2<g[0])|(m2>g[1])) if g else f2[C.sub])[None,:]*(m2[None,:]<=g1[:,None])
        if w[k]>1e-7: T=T+w[k]*y/np.maximum(np.trapezoid(y,m2,axis=1),1e-300)[:,None]
        q=y*C.V*m2; q=q/np.maximum(q.sum(1),1e-300)[:,None]; wt=h*g1*hv; s.append([(wt*q[:,(m2>a)&(m2<113)].sum(1)).sum()/wt.sum() for a in(44,50,55,60)])
    s=np.array(s); O[n]=T
    for j,a in enumerate((44,50,55,60)): print(n,'lighter hole from %d to 113 suns: before the new pairs %.3f (%.3f to %.3f), with them %.3f (%.3f to %.3f)'%(a,*q3(s[:,j],np.ones(ND)),*q3(s[:,j],w)),'mean %.3f %.3f'%(s[:,j].mean(),(w*s[:,j]).sum()),flush=True)
    print(n,'effective draws with the new pairs %.0f of %d'%(ess(S),ND))
A=[45,50,55,60,65,70,75,80,90,100,110,120]; B=np.arange(5,121,1.); f=csv.writer(open(P+'data/laws.csv','w'),lineterminator='\n'); f.writerow(['heavier','lighter','zone_per_sun','smooth_fall_per_sun'])
for a in A:
    i=np.argmin(abs(g1-a))
    for b in B[B<=a]: f.writerow([a,int(b)]+['%.3e'%np.interp(np.log(b),C.lm2,O[n][i]) for n in('gap','pairing')])
print('RESULT laws done')
