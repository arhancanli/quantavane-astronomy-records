"""S03, S05, S09 lie in the corners outside the turned field cutouts: small extra cutouts of the same exposures, put into the same arrays."""
import numpy as np,pandas as pd,os,time,requests,gzip,io,sys,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from matplotlib.path import Path
S='scratch/coll2/'; H='./'
R=requests.Session(); R.headers['User-Agent']='python-client'; os.makedirs(S+'pat',exist_ok=True)
fr=pd.read_csv(H+'data/wise_sel.csv'); c=np.cos(np.radians(60.55)); C={'A':(196.8941,-60.7570,0.082,(2,8)),'B':(197.4437,-60.3415,0.028,(4,))}; st=pd.read_csv(H+'blind.csv'); tot=bad=0; t0=time.time()
def cov(r,ra,de):
    q=np.array([[(r['ra%d'%i]-197.23)*c,r['dec%d'%i]+60.55] for i in (1,2,3,4)]); q=q.mean(0)+(q-q.mean(0))*0.985; return Path(q).contains_point(((ra-197.23)*c,de+60.55))
if 'fetch' in sys.argv:
    for n,r in fr.iterrows():
        for p,(ra,de,sz,ks) in C.items():
            f=S+'pat/%s_%s.gz'%(r.key,p)
            if os.path.exists(f) or not any(cov(r,st.ra_deg[k],st.dec_deg[k]) for k in ks): continue
            for a in range(3):
                try:
                    q=R.get(r.url+'?center=%.4f,%.4f&size=%.3f&gzip=true'%(ra,de,sz),timeout=60)
                    if q.status_code==200: open(f,'wb').write(q.content); tot+=len(q.content); break
                    if q.status_code in (400,404): open(f,'wb').write(b''); bad+=1; break
                except Exception as e: time.sleep(3)
        if n%60==0: print(n,'%.0f MB %.0f s bad %d'%(tot/1e6,time.time()-t0,bad),flush=True)
for B in (1,2):
    z=dict(np.load(S+'prep_w%d.npz'%B)); f=fr[fr.band==B].sort_values('mjd_obs').reset_index(drop=True); HP=13; F0={1:309.540,2:171.787}[B]; assert len(f)==len(z['mjd']) and np.allclose(f.mjd_obs,z['mjd'])
    for m,r in f.iterrows():
        h0=None
        for p,(ra,de,sz,ks) in C.items():
            fn=S+'pat/%s_%s.gz'%(r.key,p)
            if not os.path.exists(fn) or os.path.getsize(fn)<500: continue
            h=fits.open(io.BytesIO(gzip.open(fn).read())); 
            if h0 is None: h0=fits.Header.fromstring(gzip.open(S+'wise/%s.fits.gz'%r.key).read(60480).decode('latin1').split('END'+' '*77)[0]+'END'+' '*77)
            a=h[0].data; gx=h0['CRPIX1']-h[0].header['CRPIX1']; gy=h0['CRPIX2']-h[0].header['CRPIX2']; s=10**(-0.4*h[0].header['MAGZP'])*F0*1e3
            for k in ks:
                q=np.full((27,27),np.nan,np.float32); X0,Y0=z['O'][m,k]; ys,xs=np.mgrid[Y0-HP:Y0+HP+1,X0-HP:X0+HP+1]; jx=(xs-gx).astype(int); jy=(ys-gy).astype(int); u=(jx>=0)&(jy>=0)&(jx<a.shape[1])&(jy<a.shape[0]); q[u]=a[jy[u],jx[u]]*s
                old=z['P'][m,k]; b=np.isfinite(old)&np.isfinite(q)
                if b.sum()>50 and np.abs(old[b]-q[b]).max()>1e-4: print('MISMATCH',r.key,k,np.abs(old[b]-q[b]).max())
                z['P'][m,k]=q
    z['ok']=np.isfinite(z['P'][:,:,HP-4:HP+5,HP-4:HP+5]).mean((2,3))>0.85; print('W',B,'exposures per target',z['ok'].sum(0)[:12]); np.savez(S+'prep_w%d.npz'%B,**z)
print('RESULT patches %.0f MB %.0f s bad %d'%(tot/1e6,time.time()-t0,bad))
