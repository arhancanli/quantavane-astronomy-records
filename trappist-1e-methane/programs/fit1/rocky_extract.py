"""Official extracted spectra (x1dints, STScI pipeline, public bucket) -> 30 s time series in 0.05 um channels plus H-alpha. One segment (about 330 MB) on disk at a time, deleted afterwards. Resumable. No transit is fitted here."""
import json,os,subprocess,sys,numpy as np,time
from astropy.io import fits
R=json.load(open('data/s3_keys.json')); ED=np.round(np.arange(.6,5.3001,.05),3)
def seg(key):
    out='data/lc/'+key.split('/')[-1].replace('_nrs1_x1dints.fits','.npz')
    if os.path.exists(out): return out
    f='data/tmp/rockyair_seg.fits'
    for k in range(3):
        r=subprocess.run(['curl','-s','-f','-m','400','-o',f,'https://stpubdata.s3.amazonaws.com/'+key]).returncode
        if r==0 and os.path.getsize(f)==SZ[key]: break
        time.sleep(5)
    else: raise SystemExit('RESULT FAILED download '+key)
    h=fits.open(f,memmap=True); T=h['INT_TIMES'].data; t=np.array(T['int_mid_BJD_TDB'],float); D=h['EXTRACT1D'].data; n=len(t); assert n==len(D)
    w=np.array(D['WAVELENGTH'][0],float); ch=np.digitize(w,ED)-1; ha=np.abs(w-.6563)<.012; B=22; nb=n//B; F=np.zeros((nb,len(ED)),np.float64); E=np.zeros_like(F); N=np.zeros((nb,len(ED)),int); tb=np.zeros(nb); clip=0
    for b in range(nb):
        s=slice(b*B,(b+1)*B); x=np.array(D['FLUX'][s],float); tb[b]=t[s].mean(); m=np.nanmedian(x,0); mad=1.4826*np.nanmedian(np.abs(x-m),0); bad=~np.isfinite(x)|(np.abs(x-m)>5*np.maximum(mad,1e-12)); clip+=bad.sum(); x=np.where(bad,np.nan,x)
        y=np.nanmean(x,0); v=np.nanvar(x,0)/np.maximum((~bad).sum(0)-1,1)
        for c in range(len(ED)-1):
            q=(ch==c)&np.isfinite(y)&np.isfinite(v)
            if q.any(): F[b,c]=y[q].mean(); E[b,c]=np.sqrt(v[q].sum())/q.sum(); N[b,c]=q.sum()
        q=ha&np.isfinite(y); F[b,-1]=y[q].mean() if q.any() else np.nan
    p=h[0].header; np.savez(out,t=tb,F=F,E=E,N=N,ed=ED,n=n,clip=clip/x.shape[1]/n,cal=p['CAL_VER'],crds=p['CRDS_CTX'],obs=p['OBSERVTN'],nwave=len(w)); h.close(); os.remove(f); return out
if __name__=='__main__':
    os.makedirs('data/tmp',exist_ok=True); SZ={}; todo=[]
    order=['01331001','01331002','01331003','01331104']+[k for k in R if not k.startswith('01331')]
    for v in order:
        for a,b in R[v]:
            if a.endswith('x1dints.fits') and '/L3/' not in a and b>2e6: SZ[a]=b; todo.append(a)
    print('segments',len(todo),'GB',round(sum(SZ.values())/1e9,1),flush=True)
    for i,k in enumerate(todo): t0=time.time(); o=seg(k); print(i+1,o.split('/')[-1],round(time.time()-t0),'s',flush=True)
    n=sum(os.path.exists('data/lc/'+k.split('/')[-1].replace('_nrs1_x1dints.fits','.npz')) for k in todo); print('RESULT segments done',n,'of',len(todo))
