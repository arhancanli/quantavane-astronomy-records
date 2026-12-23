# marks and power from the simulations (score.py marks), the nine events (score.py open: only if data/OPEN exists)
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from area import *; import glob
from scipy.stats import norm
def get(fn):
    z=np.load(fn); return {k:(z[k] if z[k].ndim else float(z[k])) for k in z.files}
def sims(start=10.,cut=40.,trs=tuple(TR),F=Ly,**k):
    S={t:{} for t in trs}; yt={t:{} for t in trs}
    for n in N9:
        for fn in sorted(glob.glob(f'{HA}/data/sim/{n}_*.npz')):
            z=get(fn)
            for t in trs: S[t].setdefault(n,[]).append(F(dict(c0=z[f'{t}_c0'],**{f'R{start:g}':z[f'{t}_R{start:g}']}),start,cut,P=z[f'G_P{cut:g}'],**k)); yt[t].setdefault(n,[]).append(z[f'{t}_yt'])
    return S,yt
def L2(o,start,cut,spin='min',kind=0,flatM=False,P=None,seed=5):
    """log likelihood of one event on the plane (y, final spin)"""
    X=o[f'P{cut:g}'] if P is None else P; M=mtot(X[:,0],X[:,1]); a=lnA0(M,X[:,1],X[:,2],spin,np.random.default_rng(seed)); R=o[f'R{start:g}'][kind].astype(float); LA=o['c0']+YR
    if flatM: R=R+(LA[:,None]/2-.5*np.log((1+s1(CH))/2)[None])
    m=R.max(); E=np.exp(R-m); g=np.arange(LA[0]-3,LA[-1]+3,DY/2); h=np.histogram(a,bins=np.r_[g-DY/4,g[-1]+DY/4])[0]; j=h>0; g=g[j]; h=h[j]/h.sum()   # A_before draws on a fine grid
    v=np.array([np.interp(g[None]+Y[:,None],LA,R[:,k]-m)for k in range(len(CH))]); return (np.log((np.exp(v)*h).sum(2)+1e-300)+m).T
def zL(J): return np.sqrt(np.maximum(0,2*(J.max((-2,-1))-J[...,Y<=1e-9,:].max((-2,-1)))))
def j1(J): m=J.max((-2,-1),keepdims=True); return np.log(np.exp(J-m).mean(-1)+1e-300)+m[...,0]
def cat(S,N=4000,seed=1,boot=None):
    r=np.random.default_rng(seed); o=[]; ev=list(S); A=[np.array(S[e]) for e in ev]; N=min(N,1500) if A[0].ndim==3 else N
    if boot is not None: A=[a[boot.integers(0,len(a),len(a))] for a in A]
    J=np.zeros((N,)+A[0].shape[1:],np.float32)
    for a in A: J+=a[r.integers(0,len(a),N)].astype(np.float32)
    zl=np.zeros(N)
    if J.ndim==3: zl=zL(J); J=j1(J.astype(float))
    return np.array([[*q,p,z] for (q,p),z in zip(map(summ,J),zl)])
def fit(S,yt=None):
    """mean and scatter of the joint median; the scatter is corrected for the small number of signals per event; error of the mean by bootstrap"""
    c=cat(S); b=np.random.default_rng(7); bs=np.std([cat(S,300,int(b.integers(1e9)),b)[:,1].mean() for _ in range(40)]); k=np.mean([len(v) for v in S.values()]); return c,c[:,1].mean(),c[:,1].std()*np.sqrt(k/(k-1)),bs
def sig(p): return float(norm.isf(np.clip(p,1e-300,1)))
if __name__=='__main__':
    mode=sys.argv[1]; S,yt=sims(); n=[len(v) for v in S['G'].values()]; print('simulated signals per event',n,time.ctime())
    if mode=='marks':
        S2,_=sims(F=L2); F={}
        for t in TR:
            q=np.array([[*summ(L)[0],summ(L)[1]] for v in S[t].values() for L in v]); y=np.array([a for v in yt[t].values() for a in v]); ins=(q[:,0]<=y)&(y<=q[:,2]); m=np.mean([a for v in yt[t].values() for a in v]); F[t]=fit(S2[t]); c,mu,sd,bs=F[t]; o1=cat(S[t])
            print(f'{t}: true y {m:+.2f}; single 90% intervals hold the truth in {ins.mean():.2f} (n={len(y)}); mean error of single medians {np.mean(q[:,1]-y):+.3f} +- {np.std(q[:,1]-y)/len(y)**.5:.3f}; NINE TOGETHER: median {mu:+.3f} +- {bs:.3f}, scatter {sd:.3f}, joint 90% interval holds the truth in {np.mean((c[:,0]<=m)&(m<=c[:,2])):.2f}; chance of y<0 above 0.95 in {np.mean(c[:,3]>.95):.2f}, above 0.977 in {np.mean(c[:,3]>.977):.2f}; z_L median {np.median(c[:,4]):.2f} mean {c[:,4].mean():.2f} above 1/1.64/2/3 in {'/'.join('%.3f'%np.mean(c[:,4]>v) for v in (1,1.64,2,3))}; median z_B {sig(np.median(c[:,3])):+.2f} | old product: median {o1[:,1].mean():+.3f} z_B {sig(np.median(o1[:,3])):+.2f}')
        g=F['G']; print('POWER: typical headline if relativity is right: z_B %.2f (16 to 84 per cent %.2f to %.2f); z_C '%(sig(np.median(g[0][:,3])),*[sig(v) for v in np.quantile(g[0][:,3],[.84,.16])]),{t:round((g[1]-F[t][1])/F[t][2],2) for t in ('B0','B1')}, 'share of relativity catalogues with headline above 2 / 3: ',[round(float(np.mean(np.minimum([max(-9,sig(p)) for p in g[0][:,3]],np.min([(g[0][:,1]-F[t][1])/F[t][2] for t in ('B0','B1')],0))>x)),2) for x in (2,3)])
        for lab,k in (('my prior',dict()),('LVK-like prior',dict(spin='lvk',kind=1,flatM=True))):       # noise only
            LN={}; LM={}
            for e in N9:
                for fn in sorted(glob.glob(f'{HA}/data/sim/{e}_*.npz')): z=get(fn); LN.setdefault(e,[]).append(Ly(dict(c0=z['G_c0'],R10=z['N_R10']),10.,40.,P=z['G_P40'],**k)); LM.setdefault(e,[]).append(L2(dict(c0=z['G_c0'],R10=z['N_R10']),10.,40.,P=z['G_P40'],**k))
            p=np.array([1-summ(L)[1] for v in LN.values() for L in v]); c=cat(LM); print(f'NOISE ALONE, {lab}: chance of growth, single events mean {p.mean():.2f} (from {p.min():.2f} to {p.max():.2f}); nine together: mean {1-c[:,3].mean():.2f}, above 0.95 in {np.mean(c[:,3]<.05):.2f} of catalogues, joint median y {c[:,1].mean():+.2f}')
        for st in STARTS:                                               # sensitivity of the other cuts, simulations only
            for cu in CUTS:
                X,_=sims(st,cu,('G','B0','B1'),L2); f={t:fit(X[t]) for t in X}; print(f'start {st:g} cut {cu:g}: typical z_B {sig(np.median(f["G"][0][:,3])):.2f} z_C',{t:round((f['G'][1]-f[t][1])/f[t][2],2) for t in ('B0','B1')},'joint medians',{t:round(f[t][1],3) for t in f},'scatter G %.3f'%f['G'][2],flush=True)
