"""usage: wise_prep.py BAND. Reads the cutouts, ties every frame to Gaia, builds the empirical beam, stores patches. Own code, written from scratch."""
import sys,warnings; warnings.filterwarnings('ignore')
import numpy as np,pandas as pd,gzip,io,os
from astropy.io import fits; from astropy.wcs import WCS
from scipy.ndimage import map_coordinates,gaussian_filter
S='scratch/coll2/'; H='./'
B=int(sys.argv[1]); F0={1:309.540,2:171.787}[B]; HP=13
g=pd.read_csv(H+'data/gaia_field.csv'); st=pd.read_csv(H+'blind.csv'); fr=pd.read_csv(H+'data/wise_sel.csv'); fr=fr[fr.band==B].sort_values('mjd_obs').reset_index(drop=True)
fr=fr[[os.path.exists(S+'wise/%s.fits.gz'%k) for k in fr.key]].reset_index(drop=True); print('frames',len(fr))
c=np.cos(np.radians(60.55)); rng=np.random.default_rng(7)
g['rp']=g.phot_rp_mean_mag.fillna(g.phot_g_mean_mag-0.7); g['bprp']=(g.phot_bp_mean_mag-g.phot_rp_mean_mag).fillna(1.5).clip(0,6); g['ew1']=g.rp-0.95*g.bprp-0.05   # rough expected W1
tid=[]
for r in st.itertuples(): tid.append(int(np.hypot((g.ra-r.ra_deg)*c,g.dec-r.dec_deg).idxmin()))
X=np.c_[(g.ra-197.23)*c,g.dec+60.55]; inside=(np.abs(X[:,0])<0.21)&(np.abs(X[:,1])<0.225)
d2t=np.min([np.hypot(*(X-X[t]).T)*3600 for t in tid],0)
cand=np.where(inside&(g.phot_g_mean_mag>14.7)&(g.phot_g_mean_mag<16.3)&(d2t>20)&(g.phot_bp_mean_mag-g.phot_rp_mean_mag).between(0.7,2.2))[0]
comp=rng.permutation(cand)[:90]                                     # comparison stars: by brightness and colour only
from scipy.spatial import cKDTree
T=cKDTree(X*3600); br=np.where(inside&g.ew1.between(8.7,11.2))[0]; ref=[]
for i in br:
    n=[j for j in T.query_ball_point(X[i]*3600,16) if j!=i]; 
    if len(n)==0 or (10**(-0.4*(g.ew1.values[n]-g.ew1[i]))).sum()<0.06: ref.append(i)
ref=np.array(sorted(ref,key=lambda i:g.ew1[i])[:70]); print('ref',len(ref),'comp',len(comp))
ids=np.r_[tid,comp,ref]; kind=np.r_[np.zeros(12),np.ones(len(comp)),np.full(len(ref),2)].astype(int)
N=len(ids); M=len(fr); P=np.full((M,N,2*HP+1,2*HP+1),np.nan,np.float32); XY=np.zeros((M,len(g),2),np.float32); O=np.zeros((M,N,2),int)
for m,r in fr.iterrows():
    h=fits.open(io.BytesIO(gzip.open(S+'wise/%s.fits.gz'%r.key).read())); a=h[0].data; w=WCS(h[0].header); dt=2000+(r.mjd_obs-51544.5)/365.25-g.ref_epoch
    ra=g.ra+(g.pmra.fillna(0)*dt/3.6e6)/np.cos(np.radians(g.dec)); de=g.dec+g.pmdec.fillna(0)*dt/3.6e6
    XY[m]=np.array(w.all_world2pix(ra,de,0)).T; f=10**(-0.4*h[0].header['MAGZP'])*F0*1e3
    for k,i in enumerate(ids):
        x,y=np.rint(XY[m,i]).astype(int); O[m,k]=x,y; x0,x1=x-HP,x+HP+1; y0,y1=y-HP,y+HP+1
        if x1<=0 or y1<=0 or x0>=a.shape[1] or y0>=a.shape[0]: continue
        sx0,sy0=max(x0,0),max(y0,0); sx1,sy1=min(x1,a.shape[1]),min(y1,a.shape[0]); P[m,k,sy0-y0:sy1-y0,sx0-x0:sx1-x0]=a[sy0:sy1,sx0:sx1]*f
ok=np.isfinite(P[:,:,HP-4:HP+5,HP-4:HP+5]).mean((2,3))>0.85
# ---- beam and frame shifts
G=0.25; R=11.; ng=int(2*R/G)+1; ax=np.arange(ng)*G-R; gx,gy=np.meshgrid(ax,ax); psf=np.exp(-(gx**2+gy**2)/2/0.95**2); 
norm=lambda p:p/(p[np.hypot(gx,gy)<R].sum()*G*G); psf=norm(psf); psf2=[psf.copy(),psf.copy()]; ep=(fr.mjd_obs>56000).astype(int).values
def ev(p,dx,dy): return map_coordinates(p,[(dy+R)/G,(dx+R)/G],order=3,mode='constant')
JJ=[np.linalg.lstsq(np.c_[X[ids]*3600,np.ones(N)],XY[m][ids],rcond=None)[0][:2].T for m in range(M)]; soff=np.zeros((N,2)); rk_all=None
yy,xx=np.mgrid[-HP:HP+1,-HP:HP+1]; sh=np.zeros((M,2)); rk=np.where(kind==2)[0]; nbr={k:[j for j in T.query_ball_point(X[ids[k]]*3600,36) if np.hypot(*(X[j]-X[ids[k]]))*3600>6 and g.ew1[j]<g.ew1[ids[k]]+4.2] for k in rk}
for it in range(7):
    acc=[[],[]]; D=[[] for _ in range(M)]; K=[[] for _ in range(M)]
    der=[(np.gradient(p,G,axis=1),np.gradient(p,G,axis=0)) for p in psf2]
    for k in rk:
        fl=[]; stack=[]
        for m in range(M):
            if not ok[m,k]: continue
            d=P[m,k]; so_=JJ[m]@soff[k]; dx=xx-(XY[m,ids[k],0]+sh[m,0]+so_[0]-O[m,k,0]); dy=yy-(XY[m,ids[k],1]+sh[m,1]+so_[1]-O[m,k,1]); rr=np.hypot(dx,dy)
            u=(rr<10)&np.isfinite(d); p=ev(psf2[ep[m]],dx[u],dy[u]); cols=[p,np.ones(p.size)]
            sel=(rr[u]<4); 
            for j in nbr[k]: cols.append(ev(psf2[ep[m]],(xx-(XY[m,j,0]+sh[m,0]-O[m,k,0]))[u],(yy-(XY[m,j,1]+sh[m,1]-O[m,k,1]))[u]))
            A=np.array(cols).T; q,_,_,_=np.linalg.lstsq(A,d[u],rcond=1e-6); res=d[u]-A[:,1:]@q[1:]; F=q[0]
            if F<=0: continue
            nr=res/F-p; gx_=ev(der[ep[m]][0],dx[u],dy[u]); gy_=ev(der[ep[m]][1],dx[u],dy[u]); s=rr[u]<3.5
            z,_,_,_=np.linalg.lstsq(np.c_[-gx_[s],-gy_[s],p[s]],nr[s],rcond=None); D[m].append(z[:2]); K[m].append(k); acc[ep[m]].append(np.c_[dx[u],dy[u],nr,gx_,gy_,np.full(len(nr),m)])
    st_=np.array([np.median(D[m],0) if len(D[m])>4 else [0,0] for m in range(M)]); sh+=st_
    sky={k:[] for k in rk}                                  # small fixed offset per beam star (unseen neighbours); stars above 0.5 arcsec are dropped
    for m in range(M):
        for k,z in zip(K[m],D[m]): sky[k].append(np.linalg.solve(JJ[m],z-st_[m]))
    for k in rk:
        if len(sky[k])>20: soff[k]+=np.median(sky[k],0)
    if it>=2: rk=np.array([k for k in rk if len(sky[k])>20 and np.hypot(*soff[k])<0.5])
    soff[rk]-=np.median(soff[rk],0)
    new=[]
    for e in (0,1):
        if not acc[e]: new.append(psf2[1-e]); continue
        q=np.concatenate(acc[e]); mm=q[:,5].astype(int); q[:,2]+=q[:,3]*st_[mm,0]+q[:,4]*st_[mm,1]; ix=np.rint((q[:,0]+R)/G).astype(int); iy=np.rint((q[:,1]+R)/G).astype(int); o=(ix>=0)&(ix<ng)&(iy>=0)&(iy<ng); lab=(iy*ng+ix)[o]; v=q[o,2]; s=np.argsort(lab); lab,v=lab[s],v[s]
        cut=np.r_[0,np.searchsorted(lab,np.arange(ng*ng),'right')]; r_=np.zeros(ng*ng)
        for t in range(ng*ng):
            w_=v[cut[t]:cut[t+1]]
            if len(w_)>(5 if e else 2): r_[t]=np.median(w_)
        r_=r_.reshape(ng,ng); r_=gaussian_filter(r_,1.0 if e else 1.8); new.append(norm(np.where(np.hypot(gx,gy)<R,psf2[e]+r_,0)))
        if e: print('it',it,'stars',len(rk),'fixed offsets rms %.2f as'%np.sqrt((soff[rk]**2).mean()),'nstar/frame %.0f'%np.median([len(D[m]) for m in range(M)]),'rms step %.5f'%r_.std(),'shift step rms %.3f px'%np.sqrt((st_**2).mean()),'scatter of star offsets %.3f px'%np.median([np.std(D[m]) for m in range(M) if len(D[m])>4]),flush=True)
    psf2=new if it!=2 else [new[1].copy(),new[1]]      # 2010 beam restarts from the well sampled later beam
fw=[2*np.sqrt((p>p.max()/2).sum()*G*G/np.pi)*2.757 for p in psf2]; print('beam FWHM arcsec',np.round(fw,2),'median frame shift px',np.round(np.median(sh,0),3),'rms',np.round(sh.std(0),3))
so=np.array([np.array(D[m]).std(0) if len(D[m])>4 else [9,9] for m in range(M)]); print('offset scatter x,y',np.round(np.median(so,0),3))
np.savez(S+'prep_w%d.npz'%B,P=P,XY=XY,O=O,sh=sh,ids=ids,kind=kind,psf=np.array(psf2),ep=ep,ok=ok,visit=fr.visit.values,mjd=fr.mjd_obs.values,X=X,ew1=g.ew1.values)
