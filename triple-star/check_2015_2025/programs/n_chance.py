from r2phot import *; Z=np.load('M_star.npz'); S=frames('star',Z['M']); V=visits(S,Z['M']); T=V['t']; bad=(np.abs(T-2473.555)<.01)&(V['cb']=='bjg'); two=bad|(np.abs(T-3870.583)<.01); tess=np.abs(T-3094.7)<.6
rng=np.random.default_rng(4); y=V['y']-1.07*V['o']; z=y/V['e']; N=2000000
print('quiet visits |z|>5: with 1 frame',int(((np.abs(z)>5)&V['quiet']&(V['n']==1)).sum()),'of',int((V['quiet']&(V['n']==1)).sum()),'; 2+ frames',int(((np.abs(z)>5)&V['quiet']&(V['n']>1)).sum()),'of',int((V['quiet']&(V['n']>1)).sum()),'; |z|>4 with 2+:',int(((np.abs(z)>4)&V['quiet']&(V['n']>1)).sum()))
for n,x in(('without the bad frame',~bad),('without the bad frame and TESS night',~bad&~tess),('without both nights',~two),('without both and TESS night',~two&~tess)):
    for cl in(99,4):
        zz=np.clip(z,-cl,cl); g=V['M']/V['e']; idx=np.where(x&(V['M']<-.002))[0]; tru=(g*zz)[idx].sum(); X=np.zeros(N)
        for i in idx: p=np.where((V['cb']==V['cb'][i])&V['quiet']&((V['n']>1)==(V['n'][i]>1)))[0]; X+=g[i]*zz[p][rng.integers(len(p),size=N)]
        h=(X>=tru).sum(); from scipy.stats import norm; print('%-38s clip %2d: %.1f sd of random, as high %d of %d%s'%(n,cl,(tru-X.mean())/X.std(),h,N,'  = %.1f sigma one-sided'%norm.isf(max(h,1)/N)))
