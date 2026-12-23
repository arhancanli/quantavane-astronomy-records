# which part of the growth is only the average? areas before of one event with the ring of another; other choices; rings replaced by noise -> shuffle.json, ring/variants.npz
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from cal import *
L={};LA={};A={};B={};R={};V={};out={}; print('START',time.ctime(),flush=True); one=lambda a:np.ones(len(a))
for n in N9:
    p=getpre(n); d=[Det(n,i) for i in ('H1','L1')]; A[n]=smooth(p['a40'],p['w40'],seed=2)[:8000]; z=np.load(f'{FIRST}/on_{n}.npz')['P40']; M=z[:,0]*(1+z[:,1])**1.2/z[:,1]**.6; m1=M/(1+z[:,1]); B[n]=np.log((m1**2+(M-m1)**2)*(1+s1(z[:,2]))/2)
    for w in (.1,.4): r=Ring(d,p['tp']+10*p['Mf']*MS,round((lnAf(p)-.4)/DY)*DY,w); L[n,w]=r.like(); LA[n]=r.LA; V[f'w{w}_own_{n}']=plane(L[n,w],LA[n],A[n],one(A[n])); V[f'w{w}_first_{n}']=plane(L[n,w],LA[n],B[n],one(B[n]))
    r=Ring(d,p['tp']+10*p['Mf']*MS,round((lnAf(p)-.4)/DY)*DY); bank=noisebank(d,r,300,np.random.default_rng([5,sum(map(ord,n))])); R[n]=r.like(bank).astype(np.float32); R[n,'amp1']=(r.like(bank,'amp1')+jac(r)).astype(np.float32); out.setdefault('area_before',{})[n]=dict(second=np.exp(np.quantile(A[n],[.05,.5,.95])).tolist(),first=np.exp(np.quantile(B[n],[.05,.5,.95])).tolist(),ring_loudness=float(np.sqrt(loud(r)[0].sum())))
np.savez_compressed(D+'/ring/variants.npz',**{k:v.astype(np.float32) for k,v in V.items()})
for k in ('w0.1_own','w0.1_first','w0.4_own','w0.4_first'): q,z,l=res(sum(V[f'{k}_{n}'] for n in N9)); out[k]=dict(y=q[:3].tolist(),zB=float(z),zL=float(l)); print(k,pc(q),'z_B %.2f z_L %.2f'%(z,l),flush=True)
K={(i,j):plane(L[j,.1],LA[j],A[i],one(A[i])) for i in N9 for j in N9}; rng=np.random.default_rng(1); o=[]; J0=sum(K[n,n] for n in N9); true=res(J0)
while len(o)<400:
    g=rng.permutation(9)
    if (g!=np.arange(9)).all(): J=sum(K[N9[i],N9[g[i]]] for i in range(9)); q,z,l=res(J); o.append([q[1],z,l,J.max()])
o=np.array(o); out['shuffled']=dict(n=len(o),y=np.quantile(o[:,0],[.16,.5,.84]).tolist(),zB=[o[:,1].mean(),o[:,1].std()],zL=[o[:,2].mean(),o[:,2].std()],share_zB_as_high=np.mean(o[:,1]>=true[1]),share_likelihood_as_high=np.mean(o[:,3]>=J0.max())); print('SHUFFLED',out['shuffled'],flush=True)
for k in ('','amp1'):
    v=[]; S={n:plane((R[n] if not k else R[n,k]).astype(float),LA[n],A[n],one(A[n])) for n in N9}; rng2=np.random.default_rng(2)
    for _ in range(600): q,z,l=res(sum(S[n][rng2.integers(300)] for n in N9)); v.append([q[1],z,l])
    v=np.array(v); out['noise '+(k or 'gauss')]=dict(y=float(np.median(v[:,0])),zB=[v[:,1].mean(),v[:,1].std()],above164=np.mean(v[:,1]>1.645)); print('NOISE',k or 'gauss',out['noise '+(k or 'gauss')],flush=True)
json.dump(out,open(D+'/shuffle.json','w'),indent=1,default=float); print('RESULT events',len(A),time.ctime())
