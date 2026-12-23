"""rebuild the fast list on the complete bulge scan; same cuts as before"""
import glob,json,numpy as np,os
D=os.environ.get('WORK','./work/'); W=D+'out/'; YR=365.25
X=[]
for f in sorted(glob.glob(D+'data/s3/blg_*.npz')+glob.glob(D+'data/s3/gd_*.npz')): d=np.load(f); X.append((d['id'],d['h'],d['z'][:,:14]))
I=np.concatenate([x[0] for x in X]); H=np.concatenate([x[1] for x in X]); Z=np.concatenate([x[2] for x in X])
P0,f,tc,p,p0,p2,c,q=H[:,0],H[:,2],H[:,3],H[:,6],H[:,7],H[:,8],H[:,9],H[:,10]
t=Z[:,:,0]-tc[:,None]; y=Z[:,:,1]; e=np.hypot(Z[:,:,2],.003); w=np.where(np.isfinite(y)&(Z[:,:,2]<.1),1/e**2,0); y=np.where(w>0,y,0); t=np.where(w>0,t,0); S=np.maximum(w.sum(1),1e-9)
mt=(w*t).sum(1)/S; my=(w*y).sum(1)/S; Stt=np.maximum((w*(t-mt[:,None])**2).sum(1),1e-9); b=(w*(t-mt[:,None])*(y-my[:,None])).sum(1)/Stt; ns=(w>0).sum(1); chi=(w*(y-my[:,None]-b[:,None]*(t-mt[:,None]))**2).sum(1)/np.maximum(ns-2,1); sb=np.sqrt(np.maximum(chi,1)/Stt); f2=2*f-b; P3=2/f2; ep=sb/f2; yr=2000+(tc+mt-1544.5)/YR; r=np.log(P0/P3)/(2016.5-yr)
a=(P0/P3-1)*2/P0*YR; al=(abs(a)>.75)&(abs(a-np.round(a))<.12); Q=2*p/np.maximum(q,1e-9); ok=(ns>=3)&(p2/p<.85)&(Q>.7)&(Q<1.5)&~al; er=np.hypot(ep,1.5e-6)/(2016.5-yr); z=r/er
bl=np.array([('BLG' in i) for i in I]); np.savez_compressed(W+'full.npz',id=I,P=P0,r=r,er=er,ok=ok,bl=bl)
for nm,B in (('bulge',bl),('disk OGLE-III',~bl)):
    print(nm,'scanned',B.sum(),'usable',(ok&B).sum(),'0.5-1.6',(ok&B&(P0>.5)&(P0<=1.6)).sum(),'0.2-0.5',(ok&B&(P0>.2)&(P0<=.5)).sum())
    for lo,hi in ((.2,.35),(.35,.5),(.2,.5),(.5,.6),(.6,.85),(.85,1.6),(.5,1.6),(1.6,5)):
        k=ok&B&(P0>lo)&(P0<=hi)&(abs(z)>5); print('  %.2f-%.2f'%(lo,hi),[(u,int((k&(r<-u)).sum()),int((k&(r>u)).sum())) for u in (1e-6,2e-6,3e-6,5e-6,1e-5)])
k=ok&bl&(P0>.5)&(P0<=1.6)&(abs(z)>5)&(abs(r)>3e-6); L=[(str(I[i]),float(P0[i]),float(r[i]),float(z[i])) for i in np.where(k)[0]]; json.dump(L,open(W+'fastfull.json','w'))
old={x[0] for x in json.load(open(D+'out2/fastlist.json'))}; have={x[:-4] for x in os.listdir(D+'data/lc')}; new=[x for x in L if x[0] not in old]; done={json.loads(l)['id'] for l in open(D+'out2/fast.jsonl') if l.endswith('}\n')}
print('list',len(L),'old list',len(old),'new',len(new),'| not yet measured',sum(x[0] not in done for x in L),'of these raw curve on disk',sum(x[0] not in done and x[0] in have for x in L))
