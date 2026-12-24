exec(open('r2model.py').read()); import time; rng=np.random.default_rng(11); T0=time.time()
for v in ('1','1cut','1ld','1lin'):
    X=chain(v); X=X[rng.choice(len(X),1200,replace=False)]; D=[pars(q) for q in X]; c=np.array([shapechi(d) for d in D]); w=np.exp(-.5*(c-c.min())); w/=w.sum(); o=np.argsort(c)[:40]; R=[]
    for i in o:
        r=[]
        for t0 in (4413.77,4491.68,3094.65,4103.64):
            t=np.arange(t0-.8,t0+.8,.004); F=dips(D[i],t); r+=[t[F.argmin()],-100*F.min()]
        R.append(r+[c[i]])
    R=np.array(R); np.savez('top_%s.npz'%v,X=X[o],c=c[o]); W=w[o]/w[o].sum()
    print(v,'n',len(X),'eff %.1f'%(1/(w**2).sum()),'chi2',np.round(c[o][[0,1,2,5,10,39]],1),'median unweighted chi2 %.0f'%np.median(c)); print('   weighted: Jan %.3f %.2f%% Mar %.3f %.2f%% S65 %.3f %.2f%% S101 %.3f %.2f%%'%tuple(W@R[:,:8])); print('   best    :',np.round(R[0,:8],3)); print('   range Jan t %.3f..%.3f depth %.1f..%.1f'%(R[:15,0].min(),R[:15,0].max(),R[:15,1].min(),R[:15,1].max()),'%.0f s'%(time.time()-T0),flush=True)
