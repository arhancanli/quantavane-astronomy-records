# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# attack 5: spins. Every rival has its numbers fixed on the OLD events (m1>=28 as in the lane's rule, or >=15), then is scored on the new ones. Prior of chi_eff given q divided out; sensitivity to chi_eff included
import sys; from pop import *
rng=np.random.default_rng(3); NS=400; NP=int(sys.argv[1]); SLA=float(sys.argv[2])
u=rng.uniform(0,.99,(2,1000000))*rng.uniform(-1,1,(2,1000000)); QB=np.linspace(.05,1,20); CB=np.linspace(-1,1,101); PC=np.stack([np.histogram((u[0]+q*u[1])/(1+q),CB,density=True)[0] for q in QB])
def prior(c,q): i=np.clip(np.round((q-.05)/.05).astype(int),0,19); x=np.clip((c+1)/.02-.5,0,98.999); j=x.astype(int); r=x-j; return np.maximum(PC[i,j]*(1-r)+PC[i,j+1]*r,.01)
# sensitivity to chi: found injections against drawn ones, heavy ones
a=np.load(W_+'inj.npz'); x=a['x']; c={k:x[:,i] for i,k in enumerate(a['cols'])}; F=np.stack([c[k] for k in a['cols'] if k.endswith('far')]); F=np.where(F>=0,F,np.inf).min(0); k=(F<=1)&(c['mass1_source']>25)&(c['mass1_source']<90); lp=np.exp(c['lnpdraw_spin1_magnitude']); print('spin magnitude draw density range',np.round(np.percentile(lp,[0,50,100]),2)); w=c['weights'][k]*np.interp(c['z'][k],ZZ,DV)*(1+c['z'][k])**2.1*np.exp(-(c['lnpdraw_mass1_source']+c['lnpdraw_mass2_source_GIVEN_mass1_source']+c['lnpdraw_z'])[k])*c['mass1_source'][k]**-3; ww=w/np.exp((c['lnpdraw_spin1_magnitude']+c['lnpdraw_spin2_magnitude'])[k]); ch=c['chi_eff'][k]; q=c['mass2_source'][k]/c['mass1_source'][k]; b=np.linspace(-.6,.6,7); hf=np.histogram(ch,b,weights=ww/prior(ch,q))[0]; mid=(b[1:]+b[:-1])/2; SL=np.polyfit(mid,np.log(hf),1)[0]; print('ln VT against chi_eff: slope %.2f'%SL,np.round(hf/hf[2:4].mean(),2))
SL=SLA; print('USED slope',SL); G=np.linspace(-1,1,401); EG=np.exp(SL*G)
def pack(T,lo,hi):
    o=[]
    for n,p,cat in T:
        if not lo<=p['mass_1_source']['best']<hi: continue
        m1,m2,z,ch,src=samples(n,p,rng,3000)
        if src!='PE': 
            if (p.get('chi_eff') or {}).get('best') is None: continue
            s=(abs(p['chi_eff']['lower_error'])+abs(p['chi_eff']['upper_error']))/3.29; ch=np.clip(p['chi_eff']['best']+s*rng.normal(size=len(m1)),-.99,.99)
        q=np.clip(m2/m1,.05,1); w=(1+z)**1.1*mw(m1,m2)/prior(ch,q)*(np.abs(ch)<.995); w=w/w.sum(); s=rng.choice(len(m1),NS,p=w); o.append((n,m1[s],q[s],ch[s],src,cat))
    return o
kd,d=load('nogap',40); L=[laws(kd,d,k) for k in range(40)]; f1=np.mean([l[0] for l in L],0); f2=np.mean([l[1]/np.maximum(np.interp(np.log(60),GR,normtab(l[1],None)),1e-30) for l in L],0); N2=normtab(f2,None); mw=lambda m1,m2:np.interp(np.log(m1),GR,f1/np.maximum(N2,1e-30))*np.interp(np.log(m2),GR,f2)
To,Tn=events(OLDC),events(NEWC)
def g(c,m,s): return np.exp(-.5*((c-m)/s)**2)/s/2.50663+1e-3
W=.47; U=lambda c:(np.abs(c)<W)/(2*W)+1e-3
def nrm(m,s): # integral of p*exp(SL chi) for gauss: exp(SL m+ SL^2 s^2/2)
    return np.exp(SL*m+SL*SL*s*s/2)
NU=float(np.trapezoid(U(G)*EG,G))
kg,dg=load('gap_spin',NP); kn,dn=load('nogap_spin',NP); r=np.random.default_rng(12); un=lambda a,b:r.uniform(a,b,NP)
P={'claim':dict(t=dg['gap_low'],m=dg['mu_chi_eff_low'],s=10**dg['log_sigma_chi_eff_low']),'mass-blind mix':dict(f=un(0,1),m=un(-.06,.1),s=np.exp(un(np.log(.03),np.log(.16)))),'mix, share 0.44 as in the lane':dict(f=r.beta(44,55,NP),m=dn['mu_chi_eff_low'],s=10**dn['log_sigma_chi_eff_low']),'one bell':dict(m=un(-.1,.12),s=np.exp(un(np.log(.08),np.log(.3)))),'smooth widening in m1':dict(m=un(-.06,.1),s=np.exp(un(np.log(.05),np.log(.2))),b=un(0,3.5)),'width and mean by q':dict(m=un(-.06,.1),s=np.exp(un(np.log(.03),np.log(.4))),b=un(-6,4),k=un(-.8,.8)),'mix share changes at t':dict(t=un(28,75),f=un(0,1),f2=un(0,1),m=un(-.06,.1),s=np.exp(un(np.log(.03),np.log(.16)))),'bell to wide at t':dict(t=un(28,75),m=un(-.06,.1),s=np.exp(un(np.log(.03),np.log(.16)))),'change by total mass':dict(t=un(45,130),m=un(-.06,.1),s=np.exp(un(np.log(.03),np.log(.16))))}
def lik(name,X):   # NP x events
    v={k:z[:,None] for k,z in P[name].items()}; O=np.zeros((NP,len(X)),np.float32)
    for j,(n,m1,q,c,_,_) in enumerate(X):
        for a0 in range(0,NP,500):
            z={k:y[a0:a0+500] for k,y in v.items()}; c_=c[None]; B=lambda m,s:g(c_,m,s)/nrm(m,s); u_=U(c)[None]/NU
            if name in('claim','bell to wide at t'): p=np.where(m1[None]>z['t'],u_,B(z['m'],z['s']))
            elif name=='change by total mass': p=np.where((m1*(1+q))[None]>z['t'],u_,B(z['m'],z['s']))
            elif name in('mass-blind mix','mix, share 0.44 as in the lane'): p=z['f']*u_+(1-z['f'])*B(z['m'],z['s'])
            elif name=='one bell': p=B(z['m'],z['s'])
            elif name=='smooth widening in m1': p=B(z['m'],np.clip(z['s']*(m1[None]/40)**z['b'],.02,1.))
            elif name=='width and mean by q': p=B(z['m']+z['k']*(q[None]-.7),np.clip(z['s']*np.exp(z['b']*(q[None]-.7)),.02,1.))
            else: f=np.where(m1[None]>z['t'],z['f2'],z['f']); p=f*u_+(1-f)*B(z['m'],z['s'])
            O[a0:a0+500,j]=np.log(p.mean(1))
    return O
for lo in (28.,15.):
    Xo,Xn=pack(To,lo,1e3),pack(Tn,lo,1e3); print('=== m1 >=',lo,'old',len(Xo),'PE',sum(x[4]=='PE' for x in Xo),'new',len(Xn),'PE',sum(x[4]=='PE' for x in Xn)); R={}; KP={}; pr2=lambda n,j:(lambda y:float(y.max()+np.log(np.exp(y-y.max()).sum())))(KP[n][0]+KP[n][1].sum(1)-KP[n][1][:,j]); md=np.array([np.median(x[1]) for x in Xn]); tn={n:p['mass_1_source']['best'] for n,p,c in Tn}; tb=np.array([tn[x[0]] for x in Xn])
    for n in P:
        A,B=lik(n,Xo).astype(float),lik(n,Xn).astype(float); o=A.sum(1) if n not in('claim','mix, share 0.44 as in the lane') else np.zeros(NP); lw=o-o.max()-np.log(np.exp(o-o.max()).sum()); pr=lambda S:(lambda y:float(y.max()+np.log(np.exp(y-y.max()).sum())))(lw+S); R[n]=[pr(B.sum(1)),pr(B[:,tb>=44].sum(1)),pr(B[:,tb<44].sum(1)),pr(B[:,tb<28].sum(1)) if (tb<28).any() else 0.]; w=np.exp(lw); par=', '.join('%s %.2f(%.2f,%.2f)'%(k,*[np.interp(q_,np.cumsum(w[np.argsort(z)]),np.sort(z)) for q_ in(.5,.05,.95)]) for k,z in P[n].items()); R[n].append(lme(A.sum(1))); KP[n]=(lw,B); print('  %-24s old lnZ %.2f ess %.0f | new %.2f (>=44: %.2f, <44: %.2f, <28: %.2f) | %s'%(n,R[n][4],ess(o),*R[n][:4],par),flush=True)
        if n in('claim','mass-blind mix','bell to wide at t'): np.savez(S_+f'spin{SL}_{int(lo)}_{n.replace(" ","_")}.npz',ev=np.array([lme(lw+B[:,j]+np.log(NP)) for j in range(B.shape[1])]),names=[x[0] for x in Xn],tb=tb)
    Q={n:[pr2(n,j) for j in range(len(Xn))] for n in ('claim','mass-blind mix','smooth widening in m1','bell to wide at t')}; [print('  leave one out',a,'minus',b,'min %.2f without %s, max %.2f without %s'%((lambda d:(d.min(),Xn[d.argmin()][0],d.max(),Xn[d.argmax()][0]))(np.array(Q[a])-np.array(Q[b])))) for a,b in(('claim','mass-blind mix'),('bell to wide at t','mass-blind mix'),('bell to wide at t','smooth widening in m1'),('claim','smooth widening in m1'))]; print('RESULT slope',SL,'spins m1>=%d: claim against'%lo,{n:round(R['claim'][0]-R[n][0],2) for n in P if n!='claim'})
