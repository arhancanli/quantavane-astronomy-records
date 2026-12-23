"""Third SPHEREx version: as spx_joint, but with a tilted sky plane per image (takes up the wing light of the bright star 32 arcsec to the north-west of S06). Same treatment for all."""
import sys; sys.path.insert(0,'./code')
import numpy as np,pandas as pd,pickle
from spx_joint import S,H,sc,ids,X,sed,ev,W
ST=pickle.load(open(S+'spx_patches.pkl','rb')); vis_=lambda m:int(np.digitize(2000+(m-51544.5)/365.25,[2025.8,2026.35]))
def solve(L,k,wl,off=None,sig=.15,W0=None,plane=True,vary=None):
    L=[r for r in L if wl[0]<=r[0]<wl[1]]; J=sorted(set(j for r in L for j in r[6])); nc=3+len(J); D=[]
    if len(L)<5: return None
    pr=np.r_[np.zeros(3),np.ones(len(J))]; pi=np.r_[np.full(3,1e-9),np.full(len(J),1/sig**2)]; p=None; s=1.; wo=[]
    for r in L:
        v=vis_(r[1]); a=np.zeros((len(r[3]),nc))
        if off is None: a[:,v]=r[4]
        else:
            a[:,0]=r[4]; 
            if v==1: a[:,1]=r[4]
            if v==2: d=r[11]@np.array(off); a[:,2]=float(sed(sc['star'][k]['F1'],sc['star'][k]['F2'],r[0]))*ev(r[2],r[9],r[10],r[7]-d[0],r[8]-d[1])
        for j,c in r[6].items(): a[:,3+J.index(j)]=c
        B=np.c_[np.ones(len(a)),r[7],r[8]] if plane else np.ones((len(a),1)); D.append((a,(r[3]-r[5]).astype(float),B,0.02**2+(0.04*np.abs(r[4]+sum(r[6].values(),np.zeros(len(a)))))**2))
    for it in range(4 if W0 is None else 1):
        N=np.diag(pi).copy(); b=pi*pr; R=[]
        for n,(a,y,B,var) in enumerate(D):
            if W0 is not None: w=W0[n]
            else: w=1/var/s**2*(1 if p is None else (np.abs(R0[n])<4.5*s))
            q,_=np.linalg.qr(B*np.sqrt(w)[:,None]); aw=a*np.sqrt(w)[:,None]; yw=y*np.sqrt(w); aw-=q@(q.T@aw); yw-=q@(q.T@yw); N+=aw.T@aw; b+=aw.T@yw; R.append((aw,yw,w,var))
        p=np.linalg.solve(N,b); r_=[(yw-aw@p) for aw,yw,_,_ in R]; chi=sum((z**2).sum() for z in r_)
        if W0 is None: R0=[np.where(w>0,z/np.sqrt(np.maximum(w,1e-30))/np.sqrt(var),np.inf) for z,(aw,yw,w,var) in zip(r_,R)]; f=np.concatenate(R0); f=f[np.isfinite(f)]; s=1.4826*np.median(np.abs(f))*1.05
    return p,np.sqrt(np.diag(np.linalg.inv(N))),J,np.bincount([vis_(r[1]) for r in L],minlength=3),chi,[w for _,_,w,_ in R]
last=[np.nansum(z['F'][:,-4:]/z['E'][:,-4:]**2,1)/np.nansum(1/z['E'][:,-4:]**2,1) for z in W]; rows=[]
for wi,(wl,nm) in enumerate((((3.0,3.8),'3.0-3.8'),((4.0,5.0),'4.0-5.0'))):
    R={}
    for k,L in ST.items():
        o=solve(L,k,wl)
        if o is None: continue
        p,e,J,n,_,_=o; F0=sc['star'][k]['F%d'%(wi+1)]; f=np.where(n>=2,p[:3]*F0,np.nan); near=[j for j in J if np.hypot(*(X[j]-X[ids[k]]))*3600<7]; z=sc['star'][k]['nb%d'%(wi+1)]; R[k]=(f,e[:3]*F0,sum(p[3+J.index(j)]*z.get(j,0) for j in near),n,sum(z.get(j,0) for j in near))
    c=[k for k in R if k>=12 and np.isfinite(R[k][0]).all()]; v=np.nanmedian([R[k][0]/R[k][0].mean() for k in c],0); res=np.array([(R[k][0]/v-np.mean(R[k][0]/v))*np.sqrt(1.5) for k in c]); er=np.array([R[k][1] for k in c]); inf=max(1.,1.4826*np.median(np.abs(res/er))); q=np.array([np.mean(R[k][0]/v)/last[wi][k] for k in c]); z0=np.median(q); sc_=1.4826*np.median(np.abs(q-z0)); print('window',nm,'n',len(c),'error factor %.2f'%inf,'zero %.3f star scatter against WISE 2023-24 %.3f'%(z0,sc_),'>5 sigma %d of %d'%((np.abs(res/er/inf)>5).sum(),res.size))
    for k in range(12):
        if k in R: f,e=R[k][0]/v/z0,R[k][1]*inf/z0; rows.append(dict(star='S%02d'%(k+1),win=nm,f1=f[0],e1=e[0],f2=f[1],e2=e[1],f3=f[2],e3=e[2],z12=(f[1]-f[0])/np.hypot(e[0],e[1]),z23=(f[2]-f[1])/np.hypot(e[2],e[1]),z13=(f[2]-f[0])/np.hypot(e[0],e[2]),wise=last[wi][k],ratio=np.nanmean(f)/last[wi][k],nb_ratio=R[k][2]/z0/R[k][4] if R[k][4] else np.nan))
t=pd.DataFrame(rows); t.to_csv(H+'data/spherex_plane.csv',index=False); print(t.round(2).to_string(index=False))
for k in (5,):
    for plane in (False,True):
        o=solve(ST[k],k,(4.,5.),off=(0,0),plane=plane); W0=o[5]; f=lambda e,n:solve(ST[k],k,(4.,5.),off=(e,n),W0=W0,plane=plane)[4]; G=np.arange(-9,9.1,1.5); M=np.array([[f(e,n) for e in G] for n in G]); none=solve([r for r in ST[k]],k,(4.,5.),off=(500,500),W0=W0,plane=plane)[4]; i,j=np.unravel_index(M.argmin(),M.shape); print('S06 light of July 2026 minus July 2025, 4-5 um, sky plane %s: best place E %.1f N %.1f chi2 gain %.1f; at the star gain %.1f, extra flux there %.2f +- %.2f of its reference'%(plane,G[j],G[i],none-M.min(),none-f(0,0),o[0][2],o[1][2]))
