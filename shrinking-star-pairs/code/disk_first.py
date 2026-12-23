"""disk test, first measure, rule in A/FROZEN_DISK.md"""
import os,glob,json,numpy as np
D=os.environ.get('WORK','./work/'); W=D+'out/'; YR=365.25; O=[]
def chunk(fn):
    d=np.load(fn); I=d['id']; H=d['h']; Z=d['z'].astype(float)
    P0,f,tc,n_,T,p,p0,p2,c,q=(H[:,k] for k in (0,2,3,4,5,6,7,8,9,10)); y=Z[:,:,1]; e=np.hypot(Z[:,:,2],.003); g=np.isfinite(y)&(Z[:,:,2]<.03); x=np.where(g,Z[:,:,0]-tc[:,None],0); w=np.where(g,1/e**2,0); y=np.where(g,y,0)
    ns=g.sum(1); xx=np.where(g,x,np.nan); span=np.nanmax(np.where(ns[:,None]>0,xx,0),1)-np.nanmin(np.where(ns[:,None]>0,xx,0),1); Q=2*p/np.maximum(q,1e-9)
    base=(ns>=6)&(span>=8*YR)&(p2/p<.85)&(Q>.7)&(Q<1.5)&(P0>.2)&(P0<=1.6)
    # phases are relative to 2 f x + c x^2/2 ; continuous count: each season nearest integer to the previous one
    idx=np.where(base)[0]; r=np.full(len(I),np.nan); er=r.copy(); sc=r.copy(); chi=r.copy()
    for i in idx:
        k=g[i]; o=np.argsort(x[i,k]); t=x[i,k][o]/YR; v=y[i,k][o].copy(); s=e[i,k][o]
        v-=np.round(v-np.angle(np.exp(2j*np.pi*v).sum())/(2*np.pi))          # nearest integer against the mean phase of the scan's own solution
        A=np.vander(t,3,increasing=True)/s[:,None]; C=np.linalg.inv(A.T@A); b=C@(A.T@(v/s)); res=v-np.vander(t,3,increasing=True)@b; ch=((res/s)**2).sum()/(len(t)-3); f2=2*f[i]
        # light minimum at phase v means N(t)=2 f x + c x^2/2 - v (sign checked with the c term below)
        chi[i]=ch; sc[i]=res.std(); r[i]=-(c[i]*YR**2-2*b[2])/(f2*YR); er[i]=2*np.sqrt(C[2,2]*max(ch,1))/(f2*YR)
    return I[base],P0[base],r[base],er[base],sc[base],np.full(base.sum(),len(I))
nscan=0
for fn in sorted(glob.glob(D+'data/s3/gd4_*.npz')):
    q=chunk(fn); nscan+=int(np.load(fn)['h'].shape[0]); O.append(q[:5])
I,P0,r,er,sc=(np.concatenate([o[k] for o in O]) for k in range(5)); base=np.ones(len(I),bool)
ok=base&(sc<.03); z=r/er; L=[]
print('disk OGLE-IV scanned',len(I),'usable 0.5-1.6',(ok&(P0>.5)).sum(),'0.2-0.5',(ok&(P0<=.5)).sum(),'able to show 3e-6 at 5 sigma',(ok&(P0>.5)&(5*er<3e-6)).sum(),(ok&(P0<=.5)&(5*er<3e-6)).sum())
for lo,hi in ((.2,.35),(.35,.5),(.2,.5),(.5,.6),(.6,.85),(.85,1.6),(.5,1.6)):
    k=ok&(P0>lo)&(P0<=hi)&(abs(z)>5); print('  %.2f-%.2f'%(lo,hi),[(u,int((k&(r<-u)).sum()),int((k&(r>u)).sum())) for u in (1e-6,2e-6,3e-6,5e-6,1e-5)])
k=ok&(P0>.5)&(abs(z)>5)&(abs(r)>3e-6); L=[(str(I[i]),float(P0[i]),float(r[i]),float(er[i]),float(sc[i])) for i in np.where(k)[0]]; json.dump(L,open(W+'diskfast.json','w')); print('list',len(L)); np.savez_compressed(W+'disk.npz',id=I[base],P=P0[base],r=r[base],er=er[base],sc=sc[base],ok=ok[base])
