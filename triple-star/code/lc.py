"""light curve reader: every product, 10-minute or native; writes data/lc_<tic>/all.npz"""
import numpy as np,glob,sys,re,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits
tic=sys.argv[1]; out={}
for f in sorted(glob.glob(f'data/lc_{tic}/*.fits')):
    s,p,ex=re.search(r's(\d+)_(.+)_(\d+)\.fits',f).groups()
    with fits.open(f,memmap=False) as h:
        d=h[1].data; n=[x.upper() for x in d.names]; t=np.array(d['TIME'],float); q=np.array(d['QUALITY']) if 'QUALITY' in n else np.zeros(len(t),int)
        cols=[c for c in ('SAP_FLUX','PDCSAP_FLUX','DET_FLUX','SYS_RM_FLUX','KSPSAP_FLUX','RAW_FLUX','CORR_FLUX','PCA_FLUX','SAP_BKG','FLUX_BKG','SAP_X','SAP_Y','CENTROID_X','CENTROID_Y','MOM_CENTR1','MOM_CENTR2') if c in n]
        dat={c:np.array(d[c],float) for c in cols}
        bad=(q!=0); print(f'{s} {p:18s} {ex:>5s} n={len(t)} t={np.nanmin(t):.2f}..{np.nanmax(t):.2f} good={np.sum(~bad)}',cols)
    out[f'{s}|{p}|t']=t; out[f'{s}|{p}|q']=q
    for c in cols: out[f'{s}|{p}|{c}']=dat[c]
np.savez(f'data/lc_{tic}/all.npz',**out)
