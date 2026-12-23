# how loud must one event be? noise and masses of GW250114, one tone from 10 Mf, statistic of this note; the uncertainty of the area before shrinks with the loudness -> forecast.json
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from endings import *
os.nice(10); e=Event('GW250114_082203',10.); r=e.r; N=1000; rng=np.random.default_rng(21); bank=noisebank(e.d,r,2*N,rng); tot=float(np.sqrt((e.p['snr']**2).sum())); z=np.load(f'{FIRST}/on_GW250114_082203.npz')['P40']; M=z[:,0]*(1+z[:,1])**1.2/z[:,1]**.6; m1=M/(1+z[:,1]); w0=float(np.std(np.log((m1**2+(M-m1)**2)*(1+s1(z[:,2]))/2))); out=dict(ring=e.rho,loudness=tot,width_before=w0,signals=N,rows=[]); print('START ring %.1f of %.1f in all, ln width of the area before %.3f'%(e.rho,tot,w0),time.ctime(),flush=True)
for rho in (8.,12.,16.,20.,25.,30.,40.,60.):
    w=min(w0*e.rho/rho,.3); g={}
    for t in ('G','N0t','N0m','N7m'):
        s,_=e.signals(t,rng.uniform(0,2*np.pi,(2,N)),rho); yy=[bank[i][rng.integers(0,len(bank[i]),N)]+s[i] for i in (0,1)]; sh=np.round(np.clip(rng.normal(0,w,N),-.75,.75)/DY).astype(int); a0=rng.normal(e.at,w,8000); v=np.empty(N)
        for b in range(0,N,200):
            L=r.like([q[b:b+200] for q in yy],'loud')
            for u in np.unique(sh[b:b+200]): j=np.flatnonzero(sh[b:b+200]==u); v[b+j]=zL(plane(L[j][:,np.clip(np.arange(len(LAW))+u,0,len(LAW)-1)],r.LA,a0,np.ones(len(a0))))
        g[t]=v
    md=float(np.median(g['G'])); row=dict(ring=rho,loudness=rho*tot/e.rho,zL_relativity=md,counted={t:int((g[t]>=md).sum()) for t in g if t!='G'},sigma={t:float(sig(((g[t]>=md).sum()+.5)/(N+1))) for t in g if t!='G'},moments={t:float((md-g[t].mean())/g[t].std()) for t in g if t!='G'}); out['rows'].append(row); print(row,flush=True)
json.dump(out,open(D+'/forecast.json','w'),indent=1,default=float); print('RESULT rows',len(out['rows']),time.ctime())
