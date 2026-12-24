# published chains WITHOUT the eclipse-shape rule (tilt free, as in section 5 of the note), weighted by ASAS-SN alone (size fixed to 1): what is left for January and March?
from r2phot import *; Z=np.load('M_star.npz'); S=frames('star',Z['M']); V=visits(S,Z['M']); T=V['t']; bad=(np.abs(T-2473.555)<.01)&(V['cb']=='bjg'); two=bad|(np.abs(T-3870.583)<.01); r=V['y']-1.07*V['o']
for c in np.unique(V['cb']): j=(V['cb']==c); r[j]-=np.average(r[j&V['quiet']],weights=1/V['e'][j&V['quiet']]**2)
rng=np.random.default_rng(21); R=[]
def gain(M,x): e=V['e'][x]; return (((r[x]/e)**2).sum()-(((r[x]-M[x])/e)**2).sum())/1.2
near=np.abs(((T-4103.466+19.4)%38.8066)-19.4)<1.5
for v in('1','1cut','1ld','1lin'):
    X=chain(v); X=X[rng.choice(len(X),300,replace=False)]
    for q in X:
        d=pars(q); M=np.zeros(len(T)); M[near]=dips(d,T[near]); o=[]
        for t0 in(4413.77,4491.68): t=np.arange(t0-.7,t0+.7,.01); F=dips(d,t,both=False); o+=[t[F.argmin()],-100*F.min()]
        ci=np.sqrt(1-d['cosi']**2); so=np.sqrt(1-d['cin']**2); tilt=np.degrees(np.arccos(so*ci*np.cos(d['dOm'])+d['cin']*d['cosi'])); R.append((gain(M,~bad),gain(M,~two),shapechi(d),tilt,*o))
R=np.array(R); np.savez('tilt.npz',R=R)
def pc(x,w,p=(.16,.5,.84)): o=np.argsort(x); c=np.cumsum(w[o])/w.sum(); return np.round([x[o][np.searchsorted(c,a)] for a in p],3).tolist()
for n,w in(('dips and velocities only (tilt free)',np.ones(len(R))),('plus ASAS-SN, bad frame out',np.exp(.5*(R[:,0]-R[:,0].max()))),('plus ASAS-SN, both nights out',np.exp(.5*(R[:,1]-R[:,1].max()))),('plus eclipse shapes (as printed)',np.exp(-.5*(R[:,2]-R[:,2].min())))):
    k=R[:,5]>.05; print('%-38s effective %4.0f | tilt %s | Jan time %s depth %s | Mar time %s depth %s'%(n,w.sum()**2/(w*w).sum(),pc(R[:,3],w),pc(R[k,4],w[k]),pc(R[:,5],w),pc(R[:,6],w),pc(R[:,7],w)))
print('END')
