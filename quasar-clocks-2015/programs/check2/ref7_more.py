"""(a) fresh data only after MJD 58868; (b) cycles and frequency of pure flicker that looks as regular as the 111; (c) positions of odd matches"""
import sys,json,csv,time,numpy as np; sys.path.insert(0,'check2'); import ref2_core as r
rng=np.random.default_rng(77); src=open('check2/ref4_sim.py').read(); exec(src[src.index('def r2'):src.index('def fine')])
bl=[x for x in json.load(open('check2/out/blind_res.json')) if x['tid'][0]=='G']; A=[];N=[[] for _ in range(20)]
for x in bl:
    n=x['n']; d=r.new(x['tid']); g=d[0]>58868
    if g.sum()<12: continue
    d=tuple(q[g] for q in d)
    if len(np.unique(d[3]))*4>g.sum(): continue
    P=float(r.EPH[n]['P']); o=r.old(n); fs=r.freqs(P,np.ptp(o[0])); w=np.array(x['noise_new'][2:]); full=r.new(x['tid'])[3]; w=w[np.isin(np.unique(full),np.unique(d[3]))]; out,cell=r.score(r.suff(*o,x['noise_old'][2:],fs),r.suff(*d,w,fs),fs,r.ZZ[n],[0.]+[P*u for u in rng.random(20)]); V=[(lb,*r.slope(d,w,fs,m,cell)) for lb,m,_ in out]; A.append(V[0]); [N[i].append(V[i+1]) for i in range(20)]
A=np.array(A); f=[r.combine(np.array(q)[:,1],np.array(q)[:,2]) for q in N]; B=[r.combine(A[b,1],A[b,2]) for b in (rng.integers(0,len(A),len(A)) for _ in range(2000))]; print('FRESH after 58868: n=%d slope %.3f +- %.3f, false phases %.3f +- %.3f, >10:1 %d (false %.1f)'%(len(A),r.combine(A[:,1],A[:,2]),np.std(B),np.mean(f),np.std(f),(A[:,0]>2.3).sum(),np.mean([(np.array(q)[:,0]>2.3).sum() for q in N])),flush=True)
t0=time.time(); ps=[];cy=[];cs=[];co=[];cc=[]
for x in bl:
    n=x['n']; t,y,e,k=r.old(n); s,ta=x['noise_new'][:2]; s=np.clip(s,.03,.3); ta=np.clip(ta,50,3000); T=np.ptp(t); Pm=T/1.5; ro=r2(t,y[:,None],k,Pm)[0][0]; w=np.array(x['noise_old'][2:])[np.searchsorted(np.unique(k),k)]; L=np.linalg.cholesky(s*s*np.exp(-abs(t[:,None]-t[None])/ta)+np.diag(w**2+e**2)); Y=L@rng.standard_normal((len(t),1200)); q,Pb=r2(t,Y,k,Pm); g=q>=ro; ps.append(g.mean()); cy+=list((T/Pb[g])); co.append(T/float(r.EPH[n]['P'])); c=t[k==0]; cc.append(np.ptp(c)/float(r.EPH[n]['P']))
ps=np.array(ps); cy=np.array(cy); print('flicker as regular as the candidate (best sine R2 >= observed, >= 1.5 cycles): median %.3f, mean %.3f of curves -> of 243,500 quasars about %.0f (111 listed)'%(np.median(ps),ps.mean(),243500*ps.mean()),'| cycles of such flicker 16/50/84: %.2f %.2f %.2f; share with >= 2 cycles %.2f; observed %.2f %.2f %.2f; CRTS only %.2f'%(*np.percentile(cy,[16,50,84]),(cy>=2).mean(),*np.percentile(co,[16,50,84]),np.median(cc)),'| flicker with >=2 cycles per 243,500: %.0f'%(243500*(cy>=2).sum()/(1200*111)),'%.0f s'%(time.time()-t0))
