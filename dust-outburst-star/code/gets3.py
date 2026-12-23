"""rest of the NEOWISE exposures from IRSA's open-data copy on Amazon (range requests: header + the rows needed), two at a time; resumable"""
import csv,os,ssl,certifi,http.client,time,threading,numpy as np,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from concurrent.futures import ThreadPoolExecutor as T
C=ssl.create_default_context(cafile=certifi.where()); L=threading.local(); HOST='nasa-irsa-wise.s3.us-west-2.amazonaws.com'
def rng(p,a,b):
    for k in range(4):
        try:
            if not getattr(L,'c',None): L.c=http.client.HTTPSConnection(HOST,timeout=40,context=C)
            L.c.request('GET',p,headers={'Range':f'bytes={a}-{b}','User-Agent':'python-client'}); r=L.c.getresponse(); d=r.read()
            if r.status!=206: raise ValueError(r.status)
            return d
        except Exception as e: err=e; L.c=None; time.sleep(1.5)
    raise err
def go(j):
    n,p=j; o='data/wise/'+n+'.fits'
    if os.path.exists(o): return 1
    try:
        h=rng(p,0,2880*32-1); i=0
        while True:
            c=h[i:i+80]; i+=80
            if c[:8]==b'END     ': break
            if not c: raise ValueError('long header')
        H=fits.Header.fromstring(h[:i].decode()); off=-(-i//2880)*2880; nx,ny=H['NAXIS1'],H['NAXIS2']; w=WCS(H); x,y=w.all_world2pix(197.1699196,-60.4958503,0); x0,x1=max(0,int(x)-66),min(nx,int(x)+67); y0,y1=max(0,int(y)-66),min(ny,int(y)+67)
        if x1-x0<40 or y1-y0<40: return 0
        d=np.frombuffer(rng(p,off+y0*nx*4,off+y1*nx*4-1),'>f4').reshape(y1-y0,nx)[:,x0:x1]; H['CRPIX1']-=x0; H['CRPIX2']-=y0; fits.PrimaryHDU(d.astype('f4'),H).writeto(o+'.t',overwrite=True); os.rename(o+'.t',o); return 1
    except Exception as e: print(n,repr(e)[:80],flush=True); return 0
J=[]
for f,p in (('data/meta_neowiser_p1bm_frm.csv','/wise/neowiser/images/p1bm_frm'),('data/meta_allsky_4band_p1bm_frm.csv','/wise/allsky/images/4band_p1bm_frm')):
    for r in csv.DictReader(open(f)):
        if r['band'] in '12': n=f"{r['scan_id']}{int(r['frame_num']):03d}-w{r['band']}"; J.append((float(r['mjd_obs']),n,f"{p}/{r['scangrp']}/{r['scan_id']}/{int(r['frame_num']):03d}/{n}-int-1b.fits"))
J.sort(reverse=True); print('START',len(J),flush=True)
with T(2) as t: R=list(t.map(go,[j[1:] for j in J]))
print('RESULT',sum(R),'of',len(R),flush=True)
