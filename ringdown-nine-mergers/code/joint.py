"""All joint numbers of the paper, computed from the posterior samples in ../data (nothing else is needed; numpy and scipy).
usage: python joint.py            writes ../data/numbers.json and ../data/pseudo.npz, prints a summary
Joint value = product of the nine two-dimensional posteriors (dfreq, dtau), flat priors; x = median of dtau.
Lean = mean of x over relativity catalogues (one simulated signal per event), error = scatter of x and error of the lean added in quadrature."""
import numpy as np,json,os,sys
from scipy.ndimage import gaussian_filter
from scipy.stats import gaussian_kde,spearmanr
from scipy.interpolate import RectBivariateSpline
D=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'data')+'/'
N9='GW250331_013448 GW250813_021200 GW251116_232221 GW250727_180329 GW251105_125919 GW250904_102208 GW251117_213833 GW250727_200148 GW250904_033307'.split()
E1=np.load(D+'first_program_events.npz'); I1=np.load(D+'first_program_injections.npz'); E2=np.load(D+'second_program_events.npz'); I2=np.load(D+'second_program_injections.npz')
st=.01; e1=np.arange(-.8,2.0001,st); T=(e1[1:]+e1[:-1])/2; f2=np.arange(-.4,.4001,.005); F2=(f2[1:]+f2[:-1])/2; OUT={}
def wq(x,p,w=None):
    w=np.ones(len(x)) if w is None else w; o=np.argsort(x); c=np.cumsum(w[o]); return np.interp(p,c/c[-1],x[o])
def lp(s,w=None,h=.7,fe=e1,cap=(.25,.45),eps=1e-6):
    """log posterior density on the grid: histogram of all samples, smoothed with a Gaussian of width h*sigma*n^(-1/6), reflected at the edges of the prior"""
    s=s.astype(float); w=np.ones(len(s)) if w is None else w.astype(float); n=min(w.sum()**2/(w**2).sum(),4000)
    b=[h*min((wq(s[:,k],.84,w)-wq(s[:,k],.16,w))/2,cap[k])*n**(-1/6) for k in (0,1)]
    g=np.histogram2d(np.clip(s[:,0],fe[0]+1e-6,fe[-1]-1e-6),np.clip(s[:,1],-.8+1e-6,2-1e-6),bins=[fe,e1],weights=w)[0]
    g=gaussian_filter(g,[max(.7,b[0]/(fe[1]-fe[0])),max(.7,b[1]/st)],mode='reflect',truncate=6); return np.log(g/g.max()+eps).astype(np.float32)
def q3(L): p=np.exp(L-L.max()).sum(0); c=np.cumsum(p)/p.sum(); return np.interp([.05,.5,.95],c,T)
def cats(I,n=1500,seed=1):
    r=np.random.default_rng(seed); return np.array([q3(sum(I[e][r.integers(len(I[e]))] for e in I)) for _ in range(n)])
def boot(I,m=40,k=40,seed=5):
    """error of the lean from the finite number of simulated signals: draw them again with replacement"""
    r=np.random.default_rng(seed); return float(np.std([cats({e:[v[i] for i in r.integers(0,len(v),len(v))] for e,v in I.items()},k,int(r.integers(1e9)))[:,1].mean() for _ in range(m)]))
def report(name,obs,I,ev=N9,truth=0.,n=1500,share_boot=False):
    obs={e:obs[e] for e in ev}; I={e:I[e] for e in ev}; x=q3(sum(obs.values())); P=cats(I,n); S=np.array([q3(a) for v in I.values() for a in v]); b=P[:,1].mean(); m=np.mean([len(v) for v in I.values()]); s=P[:,1].std(); s2=s*(m/(m-1))**.5; eb=boot(I); c=lambda A: float(np.mean((A[:,0]<=truth)&(A[:,2]>=truth)))
    o=dict(x=x.round(4).tolist(),lean=b,lean_error=eb,scatter=s,scatter_corrected=s2,corrected=x[1]-b,error=float(np.hypot(s2,eb)),share_at_or_above=float(np.mean(P[:,1]>=x[1])),p95=float(np.percentile(P[:,1],95)),n_injections=len(S),n_per_event=[len(v) for v in I.values()],raw_joint_interval_contains_truth=c(P),raw_single_interval_contains_truth=c(S),mean_single_median=float(S[:,1].mean()),mean_single_median_error=float(S[:,1].std()/len(S)**.5))
    o['verdict']='COMES BACK' if x[1]>o['p95'] else 'DISFAVOURED' if x[1]-b<.11-1.645*s else 'UNDECIDED'; o['disfavoured_line']=.11-1.645*s
    if share_boot:
        r=np.random.default_rng(9); h=[np.mean(cats({e:[v[i] for i in r.integers(0,len(v),len(v))] for e,v in I.items()},150,int(r.integers(1e9)))[:,1]>=x[1]) for _ in range(30)]; o['share_range']=np.quantile(h,[.05,.95]).tolist()
    OUT[name]=o; PS[name]=P[:,1]; print(f"{name:34s} x {x[1]:+.3f} [{x[0]:+.3f},{x[2]:+.3f}] lean {b:+.3f}+-{eb:.3f} scatter {s:.3f} CORRECTED {x[1]-b:+.3f}+-{o['error']:.3f} share {o['share_at_or_above']:.2f} raw joint covers {o['raw_joint_interval_contains_truth']:.2f} single {o['raw_single_interval_contains_truth']:.2f} n {len(S)} {o['verdict']}",flush=True); return o
PS={}
def clash(name,obs,I,n=2000):
    """do the nine agree with one common value? D = 2 (sum of the nine separate maxima of ln p(dtau) - maximum of their sum); compared with relativity catalogues"""
    m=lambda L: (lambda p: np.log(p/p.max()+1e-5))(np.exp(L-L.max()).sum(0)); a={e:m(obs[e]) for e in N9}; b={e:[m(v) for v in I[e]] for e in N9}; d=lambda Z: float(-2*sum(Z).max()); r=np.random.default_rng(4); x=d(list(a.values())); P=np.array([d([b[e][r.integers(len(b[e]))] for e in N9]) for _ in range(n)]); OUT['clash, '+name]=dict(D=x,median=float(np.median(P)),share=float(np.mean(P>=x))); print('clash',name,OUT['clash, '+name])
def inj1(t,**k): return {e:[lp(I1[f][:,-2:],**k) for f in I1.files if f.startswith(f'{t}_{e}_')] for e in N9}
def drop(name,O,I):
    for l,x in ((' without GW250331',[N9[0]]),(' without GW250727_180329',[N9[3]]),(' without both',[N9[0],N9[3]])): report(name+l,O,I,[n for n in N9 if n not in x],n=1200)
if __name__=='__main__':
    # ---------- first program
    s1={n:E1[n] for n in N9}; O={n:lp(s1[n][:,4:6]) for n in N9}; G=inj1('gr'); report('first, catalogue loudness',O,G,n=4000); M=inj1('grm'); report('first, measured loudness',O,M,n=4000)
    clash('first, catalogue loudness',O,G); clash('first, measured loudness',O,M); drop('first',O,G)
    OUT['first, single']={n:wq(s1[n][:,5],[.05,.5,.95]).round(4).tolist() for n in N9}; OUT['first, single dfreq']={n:wq(s1[n][:,4],[.05,.5,.95]).round(4).tolist() for n in N9}; OUT['first, loudness']={n:float(E1[n+'_snr2max']**.5) for n in N9}
    OUT['first, smoothing']={str(h):q3(sum(lp(s1[n][:,4:6],h=h) for n in N9)).round(4).tolist() for h in (.5,.7,1.,1.4)}; g=np.array(np.meshgrid(T[::2],T[::2],indexing='ij')).reshape(2,-1)
    j=(g[0]>-.45)&(g[0]<.75); L=0
    for n in N9: d=np.full(g.shape[1],1e-300); d[j]=gaussian_kde(s1[n][:,4:6].T.astype(float))(g[:,j]); L=L+np.log(d/d.max()+1e-6)
    p=np.exp(L-L.max()).reshape(len(T[::2]),-1).sum(0); OUT['first, plain kernel density, all samples']=np.interp([.05,.5,.95],np.cumsum(p)/p.sum(),T[::2]).round(4).tolist()
    old=[]; r0=np.random.default_rng
    for sd in range(12):
        L=0
        for n in N9: a=s1[n][:,4:6].T.astype(float); a=a[:,r0(sd).choice(a.shape[1],1200,replace=False)]; d=np.full(g.shape[1],1e-300); d[j]=gaussian_kde(a)(g[:,j]); L=L+np.log(d+1e-5*d.max())
        p=np.exp(L-L.max()).reshape(len(T[::2]),-1).sum(0); old.append(float(np.interp(.5,np.cumsum(p)/p.sum(),T[::2])))
    OUT['first, 1200 samples only, twelve draws']=dict(values=np.round(old,3).tolist(),scatter=float(np.std(old)),low=min(old),high=max(old))
    r=r0(3); wk={n:(5*np.arange(len(s1[n])))%64 for n in N9}; B=[]   # chains: every fifth of the samples of 64 walkers was stored; draw whole walkers again
    for _ in range(60): B.append(q3(sum(lp(s1[n][:,4:6],w=np.bincount(r.integers(0,64,64),minlength=64)[wk[n]].astype(float)) for n in N9))[1])
    OUT['first, sampling error (walkers drawn again)']=float(np.std(B)); print('sampling error',np.std(B),'old way',OUT['first, 1200 samples only, twelve draws'])
    OUT['first, leave one out']={n:float(q3(sum(O[m] for m in N9 if m!=n))[1]) for n in N9}; OUT['first, without both']=q3(sum(O[m] for m in N9 if m not in (N9[0],N9[3]))).tolist()
    rate=lambda L:q3(L+np.log((1+T)**-2)[None,:].astype(np.float32))[1]; OUT['first, prior flat in the damping rate']=float(rate(sum(O.values()))); report('first, +0.3 injected',O,inj1('t3'),truth=.3,n=600)
    pw=lambda t: float(np.mean(PS['first, catalogue loudness']+t*(OUT['first, +0.3 injected']['lean']-OUT['first, catalogue loudness']['lean'])/.3>OUT['first, catalogue loudness']['p95'])); OUT['power again']={'0.11':pw(.11),'0.07':pw(.07)}
    # masses and spins: replace the prior of the fit by the population from which the simulated signals were drawn
    lpr=lambda s: np.log(s[:,0])+.4*np.log1p(s[:,1])-1.2*np.log(s[:,1])+sum(np.log(-np.log(np.maximum(abs(s[:,k]),1e-6)/.99)) for k in (2,3)); lpo=lambda s: np.where(s[:,1]>.5,2*np.log(s[:,1]),-30)+sum(-.5*((s[:,k]-.05)/.12)**2 for k in (2,3))
    def W(s): s=s.astype(float); a=lpo(s)-lpr(s); a-=np.quantile(a,.999); return np.exp(np.minimum(a,0))
    Op={n:lp(s1[n][:,4:6],W(s1[n]),h=.8) for n in N9}
    for t,nm in (('gr','catalogue'),('grm','measured')): report(f'first, {nm} loudness, population prior',Op,{e:[lp(I1[f][:,4:6],W(I1[f]),h=.8) for f in I1.files if f.startswith(f'{t}_{e}_')] for e in N9},n=800)
    # width against median, and what a prior flat in the damping rate does to it
    def width(nm,S,p=0):
        a=np.array([wq(np.maximum(s,-.7999),[.05,.5,.95],(1+np.maximum(s,-.7999).astype(float))**p) for s in S]); w=a[:,2]-a[:,0]; m=a[:,1]; k=np.argsort(w); OUT['width, '+nm+(', rate prior' if p else '')]=dict(n=len(a),rank=float(spearmanr(w,m)[0]),mean=float(m.mean()),error=float(m.std()/len(m)**.5),thirds=[float(m[i].mean()) for i in np.array_split(k,3)]); return w,m
    wm={}
    for t in ('gr','grm','grc'):
        X=[I1[f][:,-1] for f in I1.files if f.startswith(t+'_')]; wm[t]=width(t,X); width(t,X,-2)
    C=np.genfromtxt(D+'lvk_public_quantiles.csv',delimiter=',',skip_header=1,usecols=range(1,11)); 
    for nm,k in (('LVK public',0),('LVK public, rate prior',5)): m=C[:,k+2]; w=C[:,k+4]-C[:,k]; OUT['width, '+nm]=dict(n=len(m),rank=float(spearmanr(w,m)[0]),mean=float(m.mean()),error=float(m.std()/len(m)**.5))
    wm['lvk']=(C[:,4]-C[:,0],C[:,2])
    d=np.array([np.median(I1[f][:,1])-np.median(I1[f.replace('ze_','zx_')][:,1]) for f in I1.files if f.startswith('ze_')]); OUT['waveform']=dict(n=len(d),shift=float(d.mean()),error=float(d.std()/len(d)**.5)); ctrl=[k for k in E1.files if '_snr' not in k and '_fill' not in k and k not in N9]; OUT['controls first']={c:wq(E1[c][:,5],[.05,.5,.95]).round(3).tolist() for c in ctrl}
    if N9[0]+'_fill' in E1.files:
        OF={n:lp(E1[n+'_fill'][:,:2],E1[n+'_fill'][:,2]) for n in N9}; OUT['first, filled tails, nine events']=q3(sum(OF.values())).round(4).tolist(); OUT['first, filled tails, smoothing']={str(h):q3(sum(lp(E1[n+'_fill'][:,:2],E1[n+'_fill'][:,2],h) for n in N9)).round(4).tolist() for h in (.5,1.)}; OUT['first, filled tails, single']={n:wq(E1[n+'_fill'][:,1],[.05,.5,.95],E1[n+'_fill'][:,2]).round(4).tolist() for n in N9}; print('first, filled tails',OUT['first, filled tails, nine events'],OUT['first, filled tails, smoothing'])
        r=np.random.default_rng(8); B=[]
        for _ in range(60): B.append(q3(sum(lp(E1[n+'_fill'][:,:2],E1[n+'_fill'][:,2]*np.bincount(r.integers(0,64,64),minlength=64)[(5*np.arange(len(E1[n+'_fill'])))%64]) for n in N9))[1])
        OUT['first, sampling error, filled']=float(np.std(B)); print('sampling error filled',np.std(B))
        report('first, filled events, plain signals',OF,G,n=4000)
        FI={e:[lp(I1[f][:,:2],I1[f][:,2]) for f in I1.files if f.startswith(f'fgr_{e}_')] for e in N9}
        if min(len(v) for v in FI.values())>=4: report('first, filled tails both',OF,FI,n=4000,share_boot=True); clash('first, filled',OF,FI)
    # ---------- second program
    DF=np.linspace(-.4,.4,41); DT=np.linspace(-.8,2,57)
    def LA(z,k): a=z[k].astype(float); a=np.maximum(a-a.max(),-30); return RectBivariateSpline(DF,DT,a,kx=3,ky=3)(F2,T)
    def LB(b): b=b.astype(float); return lp(b[:,:2],b[:,2] if b.shape[1]>2 else None,fe=f2,cap=(.15,.4),eps=1e-9)
    X=np.linspace(-.8,2,281); FF=np.linspace(-.4,.4,161); GX=np.array(np.meshgrid(FF[::2],X,indexing='ij')).reshape(2,-1)
    def LK(b):  # the way frozen before opening: kernel density of 1,500 samples
        s=b.T.astype(float); s=s[:,::max(1,s.shape[1]//1500)]; k=gaussian_kde(s); r=s.copy(); r[1]=-1.6-r[1]; d=k(GX)+gaussian_kde(r,bw_method=k.factor)(GX); d=d.reshape(81,281); d=np.log(d/d.max()+1e-6); return np.array([np.interp(T,X,a) for a in d])
    kI={n:[f[:-2] for f in I2.files if f.startswith('gr_'+n) and f.endswith('_A')] for n in N9}; fill={n:[k for k in kI[n] if k+'_Bfill' in I2.files] for n in N9}
    OB={n:LB(E2[n+'_Bfill']) for n in N9}; OBp={n:LB(E2[n+'_B']) for n in N9}; IBp={n:[LB(I2[k+'_B']) for k in kI[n]] for n in N9}
    if min(len(v) for v in fill.values())>=4: IB={n:[LB(I2[k+'_Bfill']) for k in fill[n]] for n in N9}; report('second, filled tails both',OB,IB,n=4000,share_boot=True); clash('second',OB,IB); report('second, plain, same signals',OBp,{n:[LB(I2[k+'_B']) for k in fill[n]] for n in N9},n=800); drop('second',OB,IB)
    report('second, filled events, plain signals',OB,IBp,share_boot=True); report('second, plain both',OBp,IBp); report('second, frozen way',{n:LK(E2[n+'_B']) for n in N9},{n:[LK(I2[k+'_B']) for k in kI[n]] for n in N9},n=800)
    OUT['second, single']={n:wq(E2[n+'_Bfill'][:,1],[.05,.5,.95],E2[n+'_Bfill'][:,2]).round(4).tolist() for n in N9}; OUT['second, single plain']={n:wq(E2[n+'_B'][:,1],[.05,.5,.95]).round(4).tolist() for n in N9}; OUT['second, loudness']={n:float((E2[n+'_snr']**2).sum()**.5) for n in N9}
    OUT['second, leave one out']={n:float(q3(sum(OB[m] for m in N9 if m!=n))[1]) for n in N9}; OUT['second, without both']=q3(sum(OB[m] for m in N9 if m not in (N9[0],N9[3]))).tolist(); OUT['second, smoothing']={str(h):q3(sum(lp(E2[n+'_Bfill'][:,:2],E2[n+'_Bfill'][:,2],h,f2,(.15,.4),1e-9) for n in N9)).round(4).tolist() for h in (.5,.7,1.)}
    def rew(b,nw,seed,m=60):  # draw whole walkers again (samples are stored walker by walker, nw walkers per step)
        r=np.random.default_rng(seed); return float(np.std([q3(sum(LB(np.c_[b[n][:,:2],(b[n][:,2] if b[n].shape[1]>2 else 1)*np.bincount(r.integers(0,nw,nw),minlength=nw)[np.arange(len(b[n]))%nw]]) for n in N9))[1] for _ in range(m)]))
    OUT['second, sampling error, plain']=rew({n:E2[n+'_B'] for n in N9},56,6); OUT['second, sampling error, filled']=rew({n:E2[n+'_Bfill'] for n in N9},64,7); print('second, sampling error',OUT['second, sampling error, plain'],OUT['second, sampling error, filled'])
    near=[k[5:-2] for k in E2.files if k.startswith('near_')]; NB={k:LB(E2[f'near_{k}_B']) for k in near}; OUT['second, near misses']={k:q3(v).round(3).tolist() for k,v in NB.items()}; OUT['second, nine and four near misses']=q3(sum(OB.values())+sum(NB.values())).round(4).tolist()
    OUT['second, one detector']={f'{n} {d}':wq(E2[f'{n}_only{d}_B'][:,1],[.05,.5,.95]).round(3).tolist() for n in (N9[0],N9[3]) for d in ('H1','L1','E')}
    # third method: damped tone only
    for i,m in ((0,7),(1,10),(2,13)): a={n:LA(E2[n+'_A'],i) for n in N9}; b={n:[LA(I2[k+'_A'],i) for k in kI[n]] for n in N9}; report(f'third, from {m} M',a,b,share_boot=True); m==10 and (OUT.__setitem__('third, single',{n:q3(a[n]).round(4).tolist() for n in N9}),report('third, from 10 M, without GW250331',a,b,N9[1:],n=800,share_boot=True))
    c='GW250114_082203'; OUT['GW250114']=dict(first=wq(E1[c][:,5],[.05,.5,.95]).round(3).tolist(),second=wq(E2[c+'_B'][:,1],[.05,.5,.95]).round(3).tolist(),third=q3(LA(E2[c+'_A'],1)).round(3).tolist(),loudness_second=float((E2[c+'_snr']**2).sum()**.5),second_injections_with_0_inside=[int(sum(v[0]<=0<=v[2] for v in (wq(I2[k][:,1],[.05,.5,.95]) for k in I2.files if k.startswith('ctl') and k.endswith('_B')))),4])
    OUT['second key']='second, filled tails both' if 'second, filled tails both' in OUT else 'second, filled events, plain signals'; json.dump(OUT,open(D+'numbers.json','w'),indent=1); np.savez_compressed(D+'pseudo.npz',**{k.replace(', ','__').replace(' ','_'):v.astype(np.float32) for k,v in PS.items()},**{f'wm_{k}':np.array(v,dtype=np.float32) for k,v in wm.items()}); print('RESULT done')
