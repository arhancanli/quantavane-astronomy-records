"""usage: wise_fit.py BAND. Forced photometry per visit on the pixels of the single exposures; neighbours at Gaia positions."""
import sys,numpy as np,pandas as pd,pickle
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
S='scratch/coll2/'; H='./'
G=0.25; R=11.; PX=2.757
class Band:
    def __init__(s,b):
        z=np.load(S+'prep_w%d.npz'%b); s.b=b; s.__dict__.update({k:z[k] for k in z.files}); s.HP=s.P.shape[2]//2; s.T=cKDTree(s.X*3600); s.yy,s.xx=np.mgrid[-s.HP:s.HP+1,-s.HP:s.HP+1]; s.M=len(s.mjd); s.F0={1:309.540,2:171.787}[b]
        from scipy.ndimage import spline_filter
        ax=np.arange(s.psf.shape[1])*G-R; rr=np.hypot(*np.meshgrid(ax,ax)); q=[]
        for p in s.psf:                                              # beam wings go to zero at the edge (the free sky level had left a pedestal)
            p=np.where(rr<9.9,p-np.median(p[(rr>8.6)&(rr<9.7)]),0); q.append(p/(p.sum()*G*G))
        s.psf=np.array(q); import json,os
        s.prior=json.load(open(H+'data/cal.json'))['W%d'%b]['prior'] if os.path.exists(H+'data/cal.json') else 1.0; s.scale=json.load(open(H+'data/cal.json'))['W%d'%b]['scale'] if os.path.exists(H+'data/cal.json') else 1.0
        s.spl=[spline_filter(p,order=3) for p in s.psf]
        g=pd.read_csv(H+'data/gaia_field.csv'); s.bright=((g.phot_g_mean_mag<16.5)|(g.phot_rp_mean_mag<15)).values
    def ev(s,m,dx,dy): return map_coordinates(s.spl[s.ep[m]],[(dy+R)/G,(dx+R)/G],order=3,mode='constant',prefilter=False)
    def col(s,k,j,m,u,off=(0.,0.)):   # off = sky offset in arcsec (E,N) turned into pixels by the local Jacobian
        px,py=s.XY[m,j]+s.sh[m]-s.O[m,k]
        if off[0] or off[1]: d=s.jac(m)@np.array(off); px+=d[0]; py+=d[1]
        return s.ev(m,s.xx[u]-px,s.yy[u]-py)
    def jac(s,m):
        if not hasattr(s,'_J'):
            A=np.c_[s.X*3600,np.ones(len(s.X))]; sel=(np.abs(s.X)<0.15).all(1); s._J=[np.linalg.lstsq(A[sel],s.XY[q][sel],rcond=None)[0][:2].T for q in range(s.M)]
        return s._J[m]
    def groups(s,k,full,rn=36,dm=5.5):
        i=s.ids[k]; L=[j for j in s.T.query_ball_point(s.X[i]*3600,rn) if j!=i and s.ew1[j]<s.ew1[i]+dm and (full or s.bright[j])]
        d=np.hypot(*((s.X[L]-s.X[i])*3600).T) if L else np.array([]); inner=[j for j,q in zip(L,d) if q<1.7]; return [j for j,q in zip(L,d) if q>=1.7],inner
    def fit(s,k,full=True,free=0.,rfit=6.6,split=None,nit=4,refv=None,keep=False,frames=None,dip=False,w0=None,freej=()):
        """free>0: neighbours nearer than that many arcsec also get a flux per visit; split=(dE,dN): target = constant at Gaia position + variable part at that offset"""
        L,inner=s.groups(k,full); vis=np.unique(s.visit); V=len(vis); i=s.ids[k]; dn=np.hypot(*((s.X[L]-s.X[i])*3600).T) if L else np.array([])
        ex=10**(-0.4*s.ew1[L])*s.F0*1e3*s.prior if L else np.array([]); fr=[j for j,q in enumerate(dn) if (q<free and ex[j]>0.04*10**(-0.4*s.ew1[i])*s.F0*1e3) or L[j] in freej]
        if s.ok[:,k].sum()<60: return dict(k=k,F=np.full(V,np.nan),e=np.full(V,np.nan),nb={},inner=inner,nf=np.zeros(V,int),chi=np.nan)
        n0=V+len(L)+len(fr)*V; nc=n0+(1 if split is not None else 0)+(2 if dip else 0); rows=[];Y=[];E=[];ID=[]
        for m in range(s.M):
            if not s.ok[m,k] or (frames is not None and not frames[m]): continue
            d=s.P[m,k]; px,py=s.XY[m,i]+s.sh[m]-s.O[m,k]; u=np.hypot(s.xx-px,s.yy-py)<rfit; u&=np.isfinite(d); v=np.searchsorted(vis,s.visit[m]); A=np.zeros((u.sum(),nc),np.float32)
            if split is None: A[:,v]=s.col(k,i,m,u)
            else:
                A[:,n0]=s.col(k,i,m,u)
                if dip:                                              # fixed dipole at the target: takes up any constant mismatch of the beam or position
                    A[:,n0+1]=(s.col(k,i,m,u,(.2,0.))-s.col(k,i,m,u,(-.2,0.)))/.4; A[:,n0+2]=(s.col(k,i,m,u,(0.,.2))-s.col(k,i,m,u,(0.,-.2)))/.4
                if refv is None or vis[v] not in refv: A[:,v]=s.col(k,i,m,u,split)
            for q,j in enumerate(L):
                c=s.col(k,j,m,u)
                if q in fr: A[:,V+len(L)+fr.index(q)*V+v]=c
                else: A[:,V+q]=c
            rows.append(A);Y.append(d[u].astype(float));E.append(np.full(u.sum(),m));ID.append(np.c_[s.xx[u]-px,s.yy[u]-py])
        A=np.concatenate(rows).astype(float);Y=np.concatenate(Y);E=np.concatenate(E); ue,ei=np.unique(E,return_inverse=True); w=np.ones(len(Y)); mod=np.zeros(len(Y)); good=np.ones(len(Y),bool)
        pr=np.zeros(nc); pi=np.zeros(nc)
        if len(L): pr[V:V+len(L)]=ex; pi[V:V+len(L)]=1/(np.where(dn<7,0.5,1.5)*ex)**2
        for q,j in enumerate(fr): pr[V+len(L)+q*V:V+len(L)+(q+1)*V]=ex[j]; pi[V+len(L)+q*V:V+len(L)+(q+1)*V]=1/(1.5*ex[j])**2
        s0=np.array([1.48*np.median(np.abs(Y[ei==e]-np.median(Y[ei==e]))) for e in range(len(ue))])
        for it in range(nit):
            var=s0[ei]**2+(0.03*np.abs(mod))**2; w=good/var if w0 is None else w0; sw=np.bincount(ei,w); 
            mA=np.stack([np.bincount(ei,w*A[:,c]) for c in range(nc)],1)/sw[:,None]; mY=np.bincount(ei,w*Y)/sw; Ac=A-mA[ei]; Yc=Y-mY[ei]; N=(Ac*w[:,None]).T@Ac; N[np.diag_indices(nc)]+=pi+1e-12; b=(Ac*w[:,None]).T@Yc+pi*pr
            p=np.linalg.solve(N,b); mod=A@p; res=Yc-Ac@p; 
            if it<nit-1:
                s0=np.array([max(1.48*np.median(np.abs(res[(ei==e)&good]-np.median(res[(ei==e)&good]))),1e-6) for e in range(len(ue))]); good=np.abs(res)<5*np.sqrt(s0[ei]**2+(0.03*np.abs(mod))**2)
        C=np.linalg.inv(N); chi=(w*res**2).sum(); o=dict(k=k,F=p[:V],e=np.sqrt(np.diag(C)[:V]),nb=dict(zip(L,p[V:V+len(L)])),inner=inner,chi=chi,npix=int(good.sum()),const=p[n0] if split is not None else None,vis=vis,nf=np.array([(s.visit[ue]==v).sum() for v in vis]),clip=1-good.mean(),wt=w)
        o['F'][o['nf']==0]=np.nan
        if keep: o.update(res=res,off=np.concatenate(ID),m=ue[ei],good=good,w=w)
        return o
if __name__=='__main__':
    b=int(sys.argv[1]); s=Band(b); out={}
    for name,full,free in (('main',True,0.),('bright',False,0.),('free',True,15.)):
        out[name]=[s.fit(k,full=full,free=free) for k in range(len(s.ids)) if s.kind[k]<2 and not(name=='free' and k>=60)]; print(name,len(out[name]),flush=True)
    out['scale']=s.scale; out['mjd']=np.array([s.mjd[s.visit==v].mean() for v in np.unique(s.visit)]); pickle.dump(out,open(S+'fit_w%d.pkl'%b,'wb')); print('RESULT ok')
