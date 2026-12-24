import numpy as np,os,sys
b=os.path.expanduser('WORK/results/'); f=np.load(b+(sys.argv[1] if len(sys.argv)>1 else 'stage2.npz')); lam=f['lam']; Ms=np.unique(lam[1:,0]); As=np.unique(lam[1:,1]); names=list(f['names']); print('done',f['done'])
for i,n in enumerate(names):
    o=[]
    for s in (0,1):
        P=f['Pf'][i,s]; C=P[:,1:].max(0).reshape(len(Ms),-1); mx=C.max(); pa=2*(mx-C.max(0)); pm=2*(mx-C.max(1)); nn=2*(mx-P[:,0].max()); I=np.unravel_index(C.argmax(),C.shape)
        o.append((Ms[I[0]],As[I[1]],Ms[pm<1].min(),Ms[pm<1].max(),Ms[pm<5.41].min(),Ms[pm<5.41].max(),As[pa<2.71].max(),As[pa<5.41].max(),pa[0],pa[(As>=.1)].min(),min(pa[As>=.2].min(),nn),nn))
        if i==0:
            print(n,'STAGE',s+1,'2dlnL by a',dict(zip(As.tolist(),pa.round(1).tolist()))); print('   by M',dict(zip(Ms.astype(int).tolist(),pm.round(1).tolist())))
            im=P.max(1).argmax(); k=1+P[im,1:].argmax(); 
            if s==1: a=f['arg'][i,im,k]; print('   best cluster vesc,W0,p,A',f['nz'][a[0]],'centre',f['off'][a[1]].round(1),'wide',im,'M,a',lam[k])
    for s in (0,1): print('%-14s s%d M %.3g a %.3g | M68 %.3g-%.3g M99 %.3g-%.3g | a95 %.3g a99 %.3g | point %.1f a>=.1 %.1f a>=.2/none %.1f none %.1f'%((n,s+1)+tuple(o[s])))
