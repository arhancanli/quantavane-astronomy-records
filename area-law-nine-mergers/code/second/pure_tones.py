# pure_tones.py: pure damped tones instead of a merger wave (needs cal.py sim 10 800 first): sigma of the measured statistics against every no-growth ending; joint (one ratio, one spin) and the original product (spin free in each)
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from cal import *
x=float(sys.argv[1]) if len(sys.argv)>1 else 10.; Z=np.load(D+'/ring/data.npz'); C=6000; print('START',time.ctime())
for sfx,kd in (('','gauss'),('_loud','loud')):
    E=[Z[f'{x:g}_{kd}_{n}'].astype(float) for n in N9]; q,zb,zl=res(sum(E)); o=summ(sum(marg(e) for e in E)); zo=float(sig(o[3])); print(f'== start {x:g} prior {kd}: measured {pc(q)} z_B {zb:.2f} z_L {zl:.2f}; product with free spins {pc(o)} z {zo:.2f}'); best=[]
    for t in TRU:
        rng=np.random.default_rng(4); F=[np.load(f'{D}/ring/sim{x:g}_{n}.npz')[t+sfx] for n in N9]; G=[marg(f.astype(float)) for f in F]; I=[rng.integers(0,len(f),C) for f in F]; B=[];Lz=[];O=[];M=[]
        for b in range(0,C,1000): J=sum(f[i[b:b+1000]] for f,i in zip(F,I)); a,c,l=res(J.astype(float)); u=summ(sum(g[i[b:b+1000]] for g,i in zip(G,I))); B.append(c); Lz.append(l); O.append(sig(u[:,3])); M.append(np.c_[a[:,1],u[:,1]])
        B,Lz,O,M=map(np.concatenate,(B,Lz,O,M)); h=C//2; f=lambda v,z:(lambda p:'%.4f (%.1f)'%(p,sig(p)))((np.sum(v>=z)+.5)/(C+1)); lz=(3.15,2.65,2.36); print('  %-5s y %+.2f +- %.2f, z_B %.2f +- %.2f, z_L %.2f +- %.2f | nominal 1.64, 2.33, 3 reached: z_B %s; z_L %s; product %s | as high as the second program: z_B %s z_L %s product %s | as high as the first program 2.65, 3.15, 2.36: %s %s %s'%(t,M[:,0].mean(),M[:,0].std(),B.mean(),B.std(),Lz.mean(),Lz.std(),*['/'.join('%.3f'%np.mean(v>=c) for c in (1.645,2.326,3.)) for v in (B,Lz,O)],f(B,zb),f(Lz,zl),f(O,zo),f(B,2.65),f(Lz,3.15),f(O,2.36)),flush=True)
        if t=='G': yt=np.mean([getpre(n)['yrel'] for n in N9]); print('        relativity: true y %.3f, lean %+.3f (product %+.3f); corrected measured change %+.0f%% (%+.0f to %+.0f, 1 sigma)'%(yt,M[:,0].mean()-yt,M[:,1].mean()-yt,*(100*np.expm1(q[1]-M[:,0].mean()+yt+np.array([0,-1,1])*M[:,0].std()))))
print('RESULT',time.ctime())
