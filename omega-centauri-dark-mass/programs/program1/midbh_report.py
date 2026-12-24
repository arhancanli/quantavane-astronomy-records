import numpy as np,sys,os
b=os.path.expanduser('WORK/'); tag=os.environ.get('MB_TAG',''); f=np.load(b+'results/stage1%s.npz'%tag); Pf,names,lam=f['Pf'],list(f['names']),f['lam']; print('nuisance sets done',f['done'])
Ms=np.unique(lam[1:,0]); As=np.unique(lam[1:,1])
def st(P):
    # P [Mext, lam]
    none=P[:,0].max(); C=P[:,1:].max(0).reshape(len(Ms),len(As)); C0=P[0,1:].reshape(len(Ms),len(As)); mx=C.max(); i,j=np.unravel_index(C.argmax(),C.shape); pa,pm=C.max(0),C.max(1); ok=lambda p,g,d:g[np.where(2*(mx-p)<d)[0]]
    return dict(T0=2*(mx-none),M=Ms[i],a=As[j],a95=ok(pa,As,2.71).max(),a99=ok(pa,As,5.41).max(),a01=ok(pa,As,5.41).min(),Mlo=ok(pm,Ms,1.).min(),Mhi=ok(pm,Ms,1.).max(),M99=ok(pm,Ms,5.41).min(),M99u=ok(pm,Ms,5.41).max(),dpt=2*(mx-pa[0]),dbig=2*(mx-max(pa[As>=.1].max(),none)),dwide=2*(mx-none),mext=int(np.argmax(P.max(1))),mx=mx)
if __name__=='__main__':
    R={n:st(Pf[i]) for i,n in enumerate(names)}
    fk=[R[n] for n in names if n[:4]=='FAKE']; t=np.array([r['T0'] for r in fk]); print('FALSE CENTRES n=%d: T0 median %.1f, 5 largest'%(len(t),np.median(t)),np.sort(t)[-5:].round(1),' their M,a:',[(int(r['M']),float(r['a'])) for r in sorted(fk,key=lambda r:-r['T0'])[:4]])
    for k in ('point','swarm','wide','none','radial','tang'):
        r=[R[n] for n in names if n.startswith('MOCK_'+k)]; g=lambda q:np.array([x[q] for x in r])
        print('%-6s n=%d T0 med %.0f min %.0f | M med %.3g (16-84 %.3g-%.3g) M99low med %.3g | a99 med %.3g max %.3g | 2dlnL point: med %.1f max %.1f | 2dlnL a>=0.1 or wide only: med %.0f min %.0f'%(k,len(r),np.median(g('T0')),g('T0').min(),np.median(g('M')),*np.percentile(g('M'),[16,84]),np.median(g('M99')),np.median(g('a99')),g('a99').max(),np.median(g('dpt')),g('dpt').max(),np.median(g('dbig')),g('dbig').min()))
    if 'open' in sys.argv:
        for n in names[:2]: r=R[n]; print(n,{k:(float('%.4g'%v)) for k,v in r.items()}); i=names.index(n); im=r['mext']; k=1+Pf[i,im,1:].argmax(); a=f['arg'][i,im,k]; print('   best cluster vesc,W0,p,A',f['nz'][a[0]],'centre offset',f['off'][a[1]]); print('   2dlnL by a:',dict(zip(As.tolist(),(2*(r['mx']-Pf[i][:,1:].max(0).reshape(len(Ms),-1).max(0))).round(1).tolist())))
