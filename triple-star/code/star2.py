import numpy as np,sys,csv,zipfile,io,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'code')
from astropy.io import fits; from astropy.wcs import WCS; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from pix import cen
P=1.3286807; X=3508.60; ra0,de0=298.06383432922524,37.00158872156929
G=[(float(r['ra']),float(r['dec']),float(r['phot_rp_mean_mag'] or 25)) for r in csv.DictReader(open('data/gaia_cone_170.csv'))]
z=zipfile.ZipFile('data/cut_170185718/s0081.zip'); h=fits.open(io.BytesIO(z.read(z.namelist()[0])),memmap=False); d=h[1].data; t=np.array(d['TIME'],float); f=np.array(d['FLUX'],np.float32); q=np.array(d['QUALITY']); w=WCS(h[2].header)
print('frames',len(t),np.nanmin(t),np.nanmax(t),'flagged within 0.4 d of dip',int(np.sum((q!=0)&(np.abs(t-X)<.4))))
g=np.isfinite(t)&(q==0)&np.isfinite(f).all((1,2)); t,f=t[g],f[g]; k=np.argsort(np.median(f,0).ravel())[:50]; bk=np.median(f.reshape(len(f),-1)[:,k],axis=1); fb=f-bk[:,None,None]
sx,sy=w.all_world2pix([[ra0,de0]],0)[0]; ap=lambda s:fb[:,s,s].sum((1,2)); y=ap(slice(6,9)); y/=np.median(y)
clean=(np.abs(t-X)>.45)&(t<X+13)
# eclipse zero from data; template by phase from the same sector, dip excluded
best=min(np.linspace(0,P,266),key=lambda a:np.median(y[clean&(np.abs((t-t[0]-a+P/2)%P-P/2)<.02)])); T0=t[0]+best; ph=((t-T0)/P)%1; nb=160; b=np.floor(ph*nb).astype(int); tm=np.array([np.median(y[clean&(b==i)]) for i in range(nb)]); xp=(np.arange(nb)+.5)/nb; mod=np.interp(ph,xp,tm,period=1); r=y-mod
i=np.abs(t-X)<.1; print('T0',T0,'depths primary',1-tm.min(),'dip mean residual %.4f'%r[i].mean(),'phase at dip',((X-T0)/P)%1)
fig,a=plt.subplots(2,3,figsize=(17,9)); j=np.abs(t-X)<2; a[0,0].plot(t[j],y[j],'k.',ms=2); a[0,0].plot(t[j],mod[j],'r-',lw=.6); a[0,0].set_title('S81 own 3x3 photometry, red = pair folded'); a[0,1].plot(t[j],r[j],'k.',ms=2); a[0,1].set_title('minus pair'); a[0,1].grid(alpha=.3); a[0,2].plot(t[j],bk[j],'.',ms=2); a[0,2].set_title('background')
c0=cen(np.median(fb,0)); 
def show(ax,im,ti):
    ax.imshow(im,origin='lower'); ax.set_title(ti,fontsize=9); ax.plot(sx,sy,'w+',ms=12)
    for r_,d_,m in G:
        x,yy=w.all_world2pix([[r_,d_]],0)[0]
        if -.5<x<14.5 and -.5<yy<14.5 and m<17.5: ax.plot(x,yy,'o',mfc='none',mec='r',ms=max(3,(19-m)*1.8))
show(a[1,0],np.log10(np.clip(np.median(fb,0),1,None)),'median (log)')
def scaled(m1): # difference: expected image (pair template x out-of-eclipse image) minus seen
    o=np.median(fb[clean&(mod>np.percentile(mod,60))],0)/np.median(mod[clean&(mod>np.percentile(mod,60))]); return (mod[m1,None,None]*o-fb[m1]).mean(0)
D=scaled(i); show(a[1,1],D,'expected minus seen in the extra dip'); ec=clean&(np.abs((t-T0+P/2)%P-P/2)<.03)&(np.abs(t-X)<4); o=np.median(fb[clean&(mod>np.percentile(mod,60))],0); E=o-fb[ec].mean(0); show(a[1,2],E,'ordinary eclipse, out minus in')
for n,im in (('extra dip',D),('ordinary eclipse',E)): c=cen(im); print(n,'centre minus star (px) %.3f %.3f = %.1f arcsec'%(c[0]-c0[0],c[1]-c0[1],21*np.hypot(c[0]-c0[0],c[1]-c0[1])))
print('star centre',c0[:2],'WCS',sx,sy); 
k=np.abs(t-X)<.6; T=t[k]; R=r[k]; bb=np.floor(T/(1/48)).astype(int); u,ix=np.unique(bb,return_inverse=True); print('half-hour residuals (%):',' '.join('%.2f:%.1f'%(a_,100*b_) for a_,b_ in zip(np.bincount(ix,T)/np.bincount(ix),np.bincount(ix,R)/np.bincount(ix))))
print('other residual dips deeper than 3 pct (0.1 d means):',sorted({round(x,1) for x in np.arange(t[0],t[-1],.1) if (np.abs(t-x)<.05).sum()>20 and r[np.abs(t-x)<.05].mean()<-.03}))
plt.tight_layout(); plt.savefig('plots/star2_170.png',dpi=60)
