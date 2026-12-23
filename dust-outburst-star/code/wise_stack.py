"""my own half-year stacks of all WISE/NEOWISE single exposures on one north-up grid, registered on field stars. out: data/stacks.npz"""
import glob,csv,numpy as np,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import map_coordinates; from scipy.optimize import least_squares
RA,DE=197.1699196,-60.4958503; N=241; PX=1.375  # 330 arcsec, half pixels
w=WCS(naxis=2); w.wcs.crpix=[121,121]; w.wcs.crval=[RA,DE]; w.wcs.cdelt=[-PX/3600,PX/3600]; w.wcs.ctype=['RA---TAN','DEC--TAN']; yy,xx=np.mgrid[:N,:N]; sr,sd=w.all_pix2world(xx,yy,0)
F=sorted(glob.glob('data/wise/*.fits')); I=[]
for f in F:
    b=int(f.split('-w')[1][0])
    if b>2: continue
    try: h=fits.open(f)[0]; W=WCS(h.header); d=h.data.astype(float); H=h.header
    except Exception as e: print('bad',f,repr(e)[:50]); continue
    x,y=W.all_world2pix(sr,sd,0); bad=~np.isfinite(d); med=np.nanmedian(d); d[bad]=med
    m=(x<0.5)|(y<0.5)|(x>d.shape[1]-1.5)|(y>d.shape[0]-1.5); im=map_coordinates(d-med,[y,x],order=3); bm=map_coordinates(bad.astype(float),[y,x],order=1)>.05; im[m|bm]=np.nan
    if np.isfinite(im).mean()<.5: continue
    im*=10**(-.4*(H['MAGZP']-20.)); im*=(PX/2.75)**2; cd=W.wcs.cd if W.wcs.has_cd() else W.pixel_scale_matrix; pa=np.degrees(np.arctan2(cd[0,1],cd[1,1])); I.append((b,H['MJD_OBS'],pa,im.astype('f4')))
print(len(F),'files',len(I),'used',flush=True); S={}
for b in (1,2):
    J=sorted([i for i in I if i[0]==b],key=lambda i:i[1]); t=np.array([i[1] for i in J]); g=np.cumsum(np.r_[0,np.diff(t)>40]); M=[];TT=[];NN=[];PA=[]
    for k in range(g[-1]+1):
        c=np.array([J[i][3] for i in np.where(g==k)[0]]); c-=np.nanmedian(c,axis=(1,2))[:,None,None]
        md=np.nanmedian(c,0); sc=1.48*np.nanmedian(abs(c-md),0)+1e-6; sc=np.maximum(sc,np.nanmedian(sc)); c[abs(c-md)>4*sc]=np.nan; M.append(np.nanmean(c,0)); TT.append(t[g==k].mean()); NN.append(len(c)); PA.append(np.median([J[i][2] for i in np.where(g==k)[0]]))
    S[f'w{b}']=np.array(M); S[f't{b}']=np.array(TT); S[f'n{b}']=np.array(NN); S[f'pa{b}']=np.array(PA); print('W',b,[(round(2000+(x-51544.5)/365.25,2),n,int(p)) for x,n,p in zip(TT,NN,PA)])
np.savez_compressed('data/stacks.npz',**S)
