"""where is the new infrared light? before/after pictures from single exposures (S3), WISE frame tied to Gaia. args: id ra dec onset_year [hot_until_year]"""
import sys,os,csv,json,math,ssl,certifi,http.client,time,threading,numpy as np,warnings; warnings.filterwarnings('ignore')
D0='collisions/'; sys.path.insert(0,D0+'code'); sys.path.insert(0,'astronomy-planets/code')
from irsa import get; from tapr import q as gq; from astropy.io import fits; from astropy.wcs import WCS; from concurrent.futures import ThreadPoolExecutor
from scipy.ndimage import map_coordinates,maximum_filter,shift as sh; from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ID,RA,DE,ON=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); HU=float(sys.argv[5]) if len(sys.argv)>5 else ON+1.3
W='scratch/col/img/'+ID+'/'; os.makedirs(W,exist_ok=True); yr=lambda m:2000+(m-51544.5)/365.25; mj=lambda y:51544.5+(y-2000)*365.25
mf=W+'meta.csv'
if not os.path.exists(mf):
    s,t=get(f"select scan_id,frame_num,band,mjd_obs,qual_frame,moon_sep,saa_sep from neowiser_p1bm_frm where contains(point('ICRS',ra,dec),circle('ICRS',{RA},{DE},0.33))=1",110)
    if not t.startswith('scan_id'): sys.exit('meta failed '+t[-300:])
    open(mf,'w').write(t)
M=[r for r in csv.DictReader(open(mf)) if r['band'] in '12' and float(r['qual_frame'] or 0)>0]; t=np.array([float(r['mjd_obs']) for r in M]); u=np.sort(np.unique(t)); vis=np.split(u,np.where(np.diff(u)>25)[0]+1); vm=[(yr(v.mean()),v[0],v[-1]) for v in vis]
hot=[v for v in vm if ON-.05<v[0]<HU][:3]; sea=lambda y:round((y-hot[0][0])*2)%2; QU=float(sys.argv[6]) if len(sys.argv)>6 else ON-.3; q=[v for v in vm if v[0]<QU]; use=[]
for s in set(sea(h[0]) for h in hot): use+=[v for v in q if sea(v[0])==s][-3:]
use=sorted(use)+hot; print('quiet',[round(v[0],2) for v in use if v not in hot],'hot',[round(v[0],2) for v in hot]); C=ssl.create_default_context(cafile=certifi.where()); TL=threading.local()
def rng(p,a,b):
    for k in range(4):
        try:
            if not getattr(TL,'c',None): TL.c=http.client.HTTPSConnection('nasa-irsa-wise.s3.us-west-2.amazonaws.com',timeout=40,context=C)
            TL.c.request('GET',p,headers={'Range':f'bytes={a}-{b}','User-Agent':'python-client'}); r=TL.c.getresponse(); d=r.read()
            if r.status!=206: raise ValueError(r.status)
            return d
        except Exception as e: err=e; TL.c=None; time.sleep(1.5)
    raise err
def go(r):
    n=f"{r['scan_id']}{int(r['frame_num']):03d}-w{r['band']}"; o=W+n+'.fits'
    if os.path.exists(o): return 1
    try:
        p=f"/wise/neowiser/images/p1bm_frm/{r['scan_id'][-2:]}/{r['scan_id']}/{int(r['frame_num']):03d}/{n}-int-1b.fits"; h=rng(p,0,2880*32-1); i=0
        while h[i:i+8]!=b'END     ':
            i+=80
            if i>len(h): raise ValueError('header')
        H=fits.Header.fromstring(h[:i+80].decode()); off=-(-(i+80)//2880)*2880; nx,ny=H['NAXIS1'],H['NAXIS2']; w=WCS(H); x,y=w.all_world2pix(RA,DE,0); x0,x1=max(0,int(x)-56),min(nx,int(x)+57); y0,y1=max(0,int(y)-56),min(ny,int(y)+57)
        if x1-x0<70 or y1-y0<70: return 0
        d=np.frombuffer(rng(p,off+y0*nx*4,off+y1*nx*4-1),'>f4').reshape(y1-y0,nx)[:,x0:x1]; H['CRPIX1']-=x0; H['CRPIX2']-=y0; fits.PrimaryHDU(d.astype('f4'),H).writeto(o+'.t',overwrite=True); os.rename(o+'.t',o); return 1
    except Exception as e: print(n,repr(e)[:80],flush=True); return 0
J=[]
for v in use:
    for b in '12':
        x=[r for r in M if r['band']==b and v[1]<=float(r['mjd_obs'])<=v[2]]; x=x[::max(1,len(x)//12)][:13]; J+=x
print('frames',len(J),flush=True); t0=time.time()
with ThreadPoolExecutor(3) as T: ok=sum(T.map(go,J))
print('got',ok,round(time.time()-t0),'s',flush=True)
gf=W+'gaia.csv'
if not os.path.exists(gf): 
    x=gq(f"select source_id,ra,dec,phot_g_mean_mag,phot_rp_mean_mag,bp_rp from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{RA},{DE},0.036)) and phot_g_mean_mag<19.5",tries=5,to=60,n=5000); 
    if x.startswith('ERR'): sys.exit(x[:200])
    open(gf,'w').write(x)
F=lambda s:float(s) if s else 99.; G=[((F(r['ra'])-RA)*math.cos(math.radians(DE))*3600,(F(r['dec'])-DE)*3600,F(r['phot_g_mean_mag']),F(r['phot_rp_mean_mag'])) for r in csv.DictReader(open(gf))]
me=min([g for g in G if np.hypot(g[0],g[1])<1.6] or [(0,0,99,99)],key=lambda g:g[2]); print('the star in Gaia: G %.2f at %+.2f %+.2f from the asked position'%(me[2],me[0],me[1]))
N=181; PX=1.375; c0=90.; w=WCS(naxis=2); w.wcs.crpix=[91,91]; w.wcs.crval=[RA,DE]; w.wcs.cdelt=[-PX/3600,PX/3600]; w.wcs.ctype=['RA---TAN','DEC--TAN']; yy,xx=np.mgrid[:N,:N]; sr,sd=w.all_pix2world(xx,yy,0); pos=lambda dx,dy:(c0-dx/PX,c0+dy/PX)
def gfit(im,dx,dy,rad=8.):
    x,y=pos(dx,dy); m=np.hypot(xx-x,yy-y)<rad/PX; X,Y,D=xx[m],yy[m],im[m]; o=np.isfinite(D); X,Y,D=X[o],Y[o],D[o]
    mod=lambda p:p[0]*np.exp(-((X-p[1])**2+(Y-p[2])**2)/2/p[4]**2)+p[3]; p0=[np.max(D)-np.median(D),x,y,np.median(D),6.2/2.355/PX]; r=least_squares(lambda p:mod(p)-D,p0,loss='soft_l1',f_scale=1.5*np.std(D-mod(p0))+1e-9); p=r.x
    try: e=np.sqrt(np.diag(np.linalg.inv(r.jac.T@r.jac)*2*r.cost/max(1,len(D)/4-5)))*PX
    except Exception: e=np.full(5,np.nan)
    return -(p[1]-c0)*PX,(p[2]-c0)*PX,p[0],abs(p[4])*2.355*PX,e[1],e[2]
OUT={'id':ID}; fig,ax=plt.subplots(2,3,figsize=(12,8))
for b in (1,2):
    ST=[]
    for v in use:
        c=[]
        for r in J:
            if int(r['band'])!=b or not v[1]<=float(r['mjd_obs'])<=v[2]: continue
            f=W+f"{r['scan_id']}{int(r['frame_num']):03d}-w{b}.fits"
            if not os.path.exists(f): continue
            h=fits.open(f)[0]; ww=WCS(h.header); d=h.data.astype(float); x,y=ww.all_world2pix(sr,sd,0); bad=~np.isfinite(d); d[bad]=np.nanmedian(d); med=np.median(d); im=map_coordinates(d-med,[y,x],order=3); bm=map_coordinates(bad.astype(float),[y,x],order=1)>.05; im[(x<.5)|(y<.5)|(x>d.shape[1]-1.5)|(y>d.shape[0]-1.5)|bm]=np.nan; c.append(im*10**(-.4*(h.header['MAGZP']-20.))*(PX/2.75)**2)
        c=np.array(c); c-=np.nanmedian(c,axis=(1,2))[:,None,None]; md=np.nanmedian(c,0); sc=np.maximum(1.48*np.nanmedian(abs(c-md),0),1e-3); sc=np.maximum(sc,np.nanmedian(sc)); c[abs(c-md)>4*sc]=np.nan; ST.append(np.nanmean(c,0))
    ST=np.array(ST); ish=np.array([v in hot for v in use]); ss=np.array([sea(v[0]) for v in use]); df=[];rf0=np.nanmean(ST[~ish],0)
    for s in set(ss[ish]):
        k=(ss==s)&~ish
        if not k.any(): continue
        rf=np.nanmean(ST[k],0); rf=np.where(np.isfinite(rf),rf,0); pk=(rf==maximum_filter(rf,9))&(rf>0); ys,xs=np.where(pk); a=rf[ys,xs]; o=np.argsort(-a); ys,xs,a=ys[o],xs[o],a[o]; st=[(x,y) for x,y,v in zip(xs,ys,a) if 10<x<N-10 and 10<y<N-10 and np.hypot(x-c0,y-c0)>12 and v>8*1.48*np.median(abs(rf-np.median(rf)))][:40]
        gy,gx=np.gradient(rf)
        for i in np.where((ss==s)&ish)[0]:
            im=np.where(np.isfinite(ST[i]),ST[i],0); Q=[]
            for x,y in st:
                sl=np.s_[y-5:y+6,x-5:x+6]; A=np.c_[rf[sl].ravel(),-gx[sl].ravel(),-gy[sl].ravel(),np.ones(121)]; p=np.linalg.lstsq(A,im[sl].ravel(),rcond=None)[0]
                if p[0]>.5: Q.append((p[0],p[1]/p[0],p[2]/p[0]))
            m,dx,dy=np.median(np.array(Q),0) if len(Q)>=4 else (1,0,0); df.append((use[i][0],sh(im,(-dy,-dx),order=3)/m-rf))
    dm=np.mean([x[1] for x in df],0); r=gfit(dm,0,0); E=[gfit(x[1],0,0) for x in df]; sp=np.hypot(np.std([e[0] for e in E]),np.std([e[1] for e in E])) if len(E)>1 else np.nan; Q=[]
    for g in G:
        dd=np.hypot(g[0],g[1])
        if 12<dd<105 and g[3]<16 and not any((h is not g) and np.hypot(h[0]-g[0],h[1]-g[1])<10 and h[3]<g[3]+2.5 for h in G):
            z=gfit(rf0,g[0],g[1],7)
            if 4.5<z[3]<9.5 and np.hypot(z[0]-g[0],z[1]-g[1])<2: Q.append((z[0]-g[0],z[1]-g[1]))
    Q=np.array(Q); fr=np.median(Q,0) if len(Q)>2 else np.zeros(2); fs=1.48*np.median(abs(Q-fr),0) if len(Q)>2 else np.full(2,np.nan); z0=gfit(rf0,0,0)
    OUT[f'w{b}']=dict(dE=r[0]-fr[0],dN=r[1]-fr[1],fit=(r[4],r[5]),visit_spread=float(sp),fwhm=r[3],peak=r[2],before=z0[2],frame=fr.tolist(),framescatter=fs.tolist(),nframe=len(Q),visits=[(round(x[0],2),round(e[0]-fr[0],2),round(e[1]-fr[1],2),round(e[2],1)) for x,e in zip(df,E)]); ox,oy=r[0]-fr[0]-me[0],r[1]-fr[1]-me[1]; OUT[f'w{b}']['off_star']=(ox,oy); print('W%d OFFSET FROM THE STAR %+.2f %+.2f | new light at'%(b,ox,oy)+' dE %+.2f dN %+.2f (fit %.2f %.2f, between visits %.2f), width %.1f, peak %.1f against %.1f before; frame %+.2f %+.2f scatter %.2f %.2f from %d stars; visits %s'%(r[0]-fr[0],r[1]-fr[1],r[4],r[5],sp,r[3],r[2],z0[2],*fr,*fs,len(Q),OUT[f'w{b}']['visits']),flush=True)
    vm_=1.2*np.nanmax(np.nanmean(ST[ish],0)[86:95,86:95]); vd=1.1*np.nanmax(dm[86:95,86:95])
    for a,im,tt in zip(ax[b-1],(rf0,np.nanmean(ST[ish],0),dm),('before','after','after minus before')):
        a.imshow(im,origin='lower',cmap='gray_r',vmin=-.15*(vd if im is dm else vm_),vmax=vd if im is dm else vm_,extent=[c0*PX,-(N-1-c0)*PX,-c0*PX,(N-1-c0)*PX]); a.set_xlim(45,-45); a.set_ylim(-45,45); a.plot([me[0]],[me[1]],'o',ms=16,mfc='none',mec='r'); a.set_title(f'W{b} {tt}')
        for g in G:
            if 0.8<np.hypot(g[0],g[1])<45 and g[2]<18: a.plot(g[0],g[1],'+',c='c',ms=5)
fig.suptitle(f'{ID}: red = the star, blue = other Gaia stars G < 18, arcsec, north up, east left'); fig.tight_layout(); fig.savefig(D0+f'results/img_{ID}.png',dpi=65); OUT['nb']=[(round(g[0],1),round(g[1],1),round(g[2],1)) for g in G if .5<np.hypot(g[0],g[1])<10]; json.dump(OUT,open(D0+f'results/img_{ID}.json','w')); print('neighbours',OUT['nb'][:8])
