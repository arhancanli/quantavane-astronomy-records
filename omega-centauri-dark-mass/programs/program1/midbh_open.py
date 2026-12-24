import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from midbh_report import *
def Tc(P): C=P[:,1:].max(0).reshape(len(Ms),len(As)); return 2*(C[:,As<=.1].max()-max(C[:,As>=.2].max(),P[:,0].max()))
g={k:np.array([Tc(Pf[i]) for i,n in enumerate(names) if n.startswith(k)]) for k in ('FAKE','MOCK_point','MOCK_swarm','MOCK_wide','MOCK_none','MOCK_radial','MOCK_tang')}
print('Tc false centres median %.1f, five largest'%np.median(g['FAKE']),np.sort(g['FAKE'])[-5:].round(1)); print({k:(round(float(np.median(v)),1),round(float(v.min()),1)) for k,v in g.items() if k!='FAKE'})
R={n:st(Pf[i]) for i,n in enumerate(names)}
print('coverage M 99 % interval holds 3e4:',{k:'%d/%d'%(sum((R[n]['M99']<=3.05e4)&(R[n]['M99u']>=2.95e4) for n in names if n.startswith('MOCK_'+k)),sum(n.startswith('MOCK_'+k) for n in names)) for k in ('point','swarm','radial','tang')},'swarm a99>=0.05: %d/10'%sum(R[n]['a99']>=.045 for n in names if n.startswith('MOCK_swarm')))
for i in (0,1):
    n=names[i]; r=R[n]; print('OPENED',n,{k:float('%.4g'%v) for k,v in r.items()},'Tc %.1f'%Tc(Pf[i])); im=r['mext']; k=1+Pf[i,im,1:].argmax(); a=f['arg'][i,im,k]; print('   best vesc,W0,p,A',f['nz'][a[0]],'centre',f['off'][a[1]].round(1),'wide',im)
    C=Pf[i][:,1:].max(0).reshape(len(Ms),-1); print('   2dlnL by a:',dict(zip(As.tolist(),(2*(r['mx']-C.max(0))).round(1).tolist()))); print('   2dlnL by M:',dict(zip(Ms.astype(int).tolist(),(2*(r['mx']-C.max(1))).round(1).tolist()))); print('   none/1e5/2.5e5 wide only:',(2*(r['mx']-Pf[i][:,0])).round(1), ' lim M at a:',[(float(a_),int(Ms[C[:,j].argmax()])) for j,a_ in enumerate(As)])
