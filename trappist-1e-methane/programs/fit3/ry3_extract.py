"""Own reading of the official x1dints for two visits: plain sum of the pixels of a channel, no clipping per bin except single values 8 sigma off the running median of their pixel. Written in the format of the lane's series."""
import json,os,subprocess,sys,time,shutil,glob; C2=os.path.dirname(os.path.abspath(__file__))+'/'; sys.path[:0]=[C2]; import numpy as np; from astropy.io import fits
from scipy.ndimage import median_filter
K=json.load(open(C2+'../data/s3_keys.json')); ED=np.round(np.arange(.6,5.3001,.05),3); os.makedirs(C2+'own',exist_ok=True); os.makedirs(C2+'raw',exist_ok=True)
for v in ('01331003','06456001'):
    for a,b in K[v]:
        if not a.endswith('x1dints.fits') or '/L3/' in a or b<2e6: continue
        o=C2+'own/'+a.split('/')[-1].replace('_nrs1_x1dints.fits','.npz'); f=C2+'raw/ry3_seg.fits'
        if os.path.exists(o): continue
        t0=time.time(); r=subprocess.run(['curl','-s','-f','-m','500','-o',f,'https://stpubdata.s3.amazonaws.com/'+a]).returncode
        if r or os.path.getsize(f)!=b: print('FAILED',a,r); continue
        with fits.open(f,memmap=True) as h:
            t=np.array(h['INT_TIMES'].data['int_mid_BJD_TDB'],float); D=h['EXTRACT1D'].data; w=np.array(D['WAVELENGTH'][0],float); p=np.where((w>.64)&(w<5.2))[0]; n=len(t)//22; X=np.empty((len(t),len(p)),np.float32); step=2000
            for i in range(0,len(t),step): X[i:i+step]=np.array(D['FLUX'][i:i+step])[:,p]
        w=w[p]; bad=~np.isfinite(X); nb=0
        for j in range(len(p)):
            x=X[:,j]; q=np.isfinite(x)
            if q.sum()<len(x)/2: X[:,j]=np.nan; continue
            x=np.where(q,x,np.median(x[q])); m=median_filter(x,41); s=1.4826*np.median(abs(x-m)); z=(abs(x-m)>8*s)|~q; nb+=z.sum(); X[:,j]=np.where(z,m,x)
        Y=X[:n*22].reshape(n,22,-1).mean(1); T=t[:n*22].reshape(n,22).mean(1); F=np.zeros((n,len(ED))); N=np.zeros((n,len(ED)),int); c=np.digitize(w,ED)-1
        for k in range(len(ED)-1):
            q=(c==k)&np.isfinite(Y[0])
            if q.any(): F[:,k]=Y[:,q].mean(1); N[:,k]=q.sum()
        F[:,-1]=Y[:,(abs(w-.6563)<.012)&np.isfinite(Y[0])].mean(1); np.savez(o,t=T,F=F,E=F*0,N=N,ed=ED); os.remove(f); print(o.split('/')[-1],'integrations',len(t),'replaced share %.5f'%(nb/X.size),round(time.time()-t0),'s',flush=True)
import pickle,ry3_fit as F, ry3_run as R
V,ld,sig=pickle.load(open(C2+'prep.pkl','rb')); os.makedirs(C2+'ownall',exist_ok=True)
for f in glob.glob(C2+'../data/lc/*.npz'):
    d=C2+'ownall/'+os.path.basename(f); o=C2+'own/'+os.path.basename(f)
    if not os.path.lexists(d): os.symlink(o if os.path.exists(o) else os.path.abspath(f),d)
W,_=F.prepare(ldin=ld,src=C2+'ownall/')
for n in (R.CH,R.CO):
    w=F.weights(R.TT[n],R.WL,sig); lab,x1,*_=F.depths(W,R.series(W,w)); _,x0,C,*_=F.depths(V,R.series(V,w))
    for i,l in enumerate(lab):
        if l[0] in('01331003','06456001'): print(n,l,'lane extraction %+.2f, own extraction %+.2f, error %.2f'%(x0[i],x1[i],C[i,i]**.5))
print('RESULT extraction check, files',len(glob.glob(C2+'own/*.npz')))
