import numpy as np,zipfile,io,sys,csv,json,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'code')
from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
I=json.load(open('data/inner_421.json')); P,T0=I['P'],I['T0']; ra0,de0=216.84146617235012,-82.49878378092181
def pm(dt): return ra0+(-8.21/3.6e6/np.cos(np.radians(de0)))*dt*0, de0
G=[(float(r['ra']),float(r['dec']),float(r['phot_rp_mean_mag'] or 25),r['source_id']) for r in csv.DictReader(open('data/gaia_cone_421.csv'))]
EXT={65:(3094.65,.19),101:(4103.66,.17)}
def cut(s):
    z=zipfile.ZipFile(f'data/cut_421256472/s{s:04d}.zip'); h=fits.open(io.BytesIO(z.read(z.namelist()[0])),memmap=False); d=h[1].data
    t=np.array(d['TIME'],float); f=np.array(d['FLUX'],np.float32); q=np.array(d['QUALITY']); w=WCS(h[2].header); h.close(); return t,f,q,w
def cen(im,er=None):
    yy,xx=np.mgrid[:im.shape[0],:im.shape[1]]; 
    from scipy.special import erf
    def mod(p): x,y,a,s,b=p; g=lambda u,c:.5*(erf((u-c+.5)/s/2**.5)-erf((u-c-.5)/s/2**.5)); return a*g(xx,x)*g(yy,y)+b
    k=(np.abs(xx-7)<=2.5)&(np.abs(yy-7)<=2.5); r=least_squares(lambda p:(mod(p)-im)[k],[7,7,np.nansum(im[k]),.8,0],bounds=([4,4,-1e9,.4,-1e9],[10,10,1e9,2,1e9]),x_scale=[1,1,max(abs(np.nansum(im[k])),1),1,max(np.nanstd(im),1e-3)]); return r.x
def ph(t): return (t-T0+P/2)%P-P/2
for s in ((65,101) if __name__=="__main__" else ()):
    t,f,q,w=cut(s); g=np.isfinite(t)&(q==0)&np.isfinite(f).all((1,2)); t,f=t[g],f[g]; x0,w0=EXT[s]; print('S',s,'frames',len(t),'lost in dip:',round((x0-.3),2),int(np.sum(~g)))
    bk=np.median(f.reshape(len(f),-1)[:,np.argsort(np.median(f,0).ravel())[:60]],axis=1); fb=f-bk[:,None,None]
    ap=fb[:,6:9,6:9].sum((1,2)); med=np.median(ap)
    sx,sy=w.all_world2pix([[ra0,de0]],0)[0]
    out=[]
    ev=[('extra',x0,w0)]+[(f'inner {c:.2f}',c,.075) for c in T0+P*np.arange(np.floor((x0-5-T0)/P),np.ceil((x0+5-T0)/P)+1) if abs(c-x0)<5.2 and abs(c-x0)>.35 and (np.abs(t-c)<.07).sum()>15]
    fig,ax=plt.subplots(2,4,figsize=(17,8.6))
    base=np.median(fb,0); 
    def show(a,im,ti):
        a.imshow(im,origin='lower',cmap='viridis'); a.set_title(ti,fontsize=9)
        for r,d,m,i in G:
            x,y=w.all_world2pix([[r,d]],0)[0]
            if -.5<x<14.5 and -.5<y<14.5 and m<19: a.plot(x,y,'o',mfc='none',mec='r',ms=max(3,(20-m)*1.7))
        a.plot(sx,sy,'w+',ms=12)
    show(ax[0,0],np.log10(np.clip(base,1,None)),f'S{s} median image (log), red = Gaia Rp<19'); c0=cen(base); print(' star centre in image: %.3f %.3f  WCS: %.3f %.3f'%(c0[0],c0[1],sx,sy))
    k=1
    for nm,c,h in ev:
        i=np.abs(t-c)<h*.6; lo=.55 if nm=='extra' else .16; hi=lo+.35; oL=(t>c-hi)&(t<c-lo); oR=(t>c+lo)&(t<c+hi)
        for a,b,h2 in ((x0,.33,0),): 
            if nm!='extra': oL&=np.abs(t-a)>b; oR&=np.abs(t-a)>b
        for e in T0+P*np.arange(-900,900): 
            if nm=='extra' and abs(e-c)<2: oL&=np.abs(t-e)>.13; oR&=np.abs(t-e)>.13
        parts=[np.mean(fb[z],0) for z in (oL,oR) if z.sum()>10]; o=np.mean(parts,0); d=o-np.mean(fb[i],0)
        # bootstrap error
        rng=np.random.default_rng(0); B=[]; ii=np.nonzero(i)[0]; oo=np.nonzero(oL|oR)[0]
        for _ in range(60): 
            B.append(cen(np.mean(fb[rng.choice(oo,len(oo))],0)-np.mean(fb[rng.choice(ii,len(ii))],0))[:2])
        cc=cen(d); er=np.std(B,0); dep=d[6:9,6:9].sum()/o[6:9,6:9].sum()
        off=np.hypot(cc[0]-c0[0],cc[1]-c0[1])*21; print(f'  {nm:16s} n_in {i.sum()} n_out {oL.sum()}/{oR.sum()} depth(3x3) {dep:.4f}  dip centre {cc[0]:.3f} {cc[1]:.3f} +- {er[0]:.3f} {er[1]:.3f}  minus star: {cc[0]-c0[0]:+.3f} {cc[1]-c0[1]:+.3f} px = {off:.1f} arcsec, width {cc[3]:.2f}')
        if k<6: show(ax.flat[k],d,f'{nm}: out minus in (bright = lost light)'); k+=1
    # several apertures over the extra dip
    a=ax[1,2]
    for lab,sl in (('1 px',(slice(7,8),slice(7,8))),('3x3',(slice(6,9),slice(6,9))),('5x5',(slice(5,10),slice(5,10)))):
        y=fb[:,sl[0],sl[1]].sum((1,2)); j=np.abs(t-x0)<1.1; b=np.floor(t[j]/(.02)).astype(int); u,ix=np.unique(b,return_inverse=True); yb=np.bincount(ix,y[j])/np.bincount(ix); yb/=np.median(yb[:12]); a.plot(np.bincount(ix,t[j])/np.bincount(ix),yb+{'1 px':0,'3x3':-.03,'5x5':-.06}[lab],'.-',ms=3,lw=.5,label=lab)
    a.legend(fontsize=7); a.set_title('extra dip in 3 apertures (shifted)',fontsize=9); a.grid(alpha=.3)
    a=ax[1,3]; j=np.abs(t-x0)<1.1; a.plot(t[j],bk[j],'.',ms=2); a.set_title('background level (counts/px)',fontsize=9)
    print('  background around dip: before %.1f in %.1f after %.1f ; star flux 3x3 %.0f'%(np.median(bk[(t>x0-1)&(t<x0-.4)]),np.median(bk[np.abs(t-x0)<.15]),np.median(bk[(t>x0+.35)&(t<x0+.8)]),med))
    # time gaps in the dip
    j=np.abs(t-x0)<.45; print('  largest gap inside dip (min): %.1f'%(np.max(np.diff(t[j]))*1440))
    plt.tight_layout(); plt.savefig(f'plots/pix_421_s{s}.png',dpi=60); del f,fb
