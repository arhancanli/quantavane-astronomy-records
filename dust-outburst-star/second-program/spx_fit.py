"""SPHEREx: flux of every target and comparison star in every image; neighbours fixed at their WISE brightness, spectrum interpolated between W1 and W2."""
import sys,warnings; warnings.filterwarnings('ignore')
sys.path.insert(0,'./code')
import numpy as np,pandas as pd,glob,pickle,os
from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import map_coordinates,spline_filter
from scipy.spatial import cKDTree
S='scratch/coll2/'; H='./'
g=pd.read_csv(H+'data/gaia_field.csv'); sc=pickle.load(open(S+'scene.pkl','rb')); ids,kind,X,ew1=sc['ids'],sc['kind'],sc['X'],sc['ew1']; T=cKDTree(X*3600)
BAD=sum(1<<b for b in (0,1,2,6,7,9,10,11,14,15,17,19)); L1,L2=np.log(3.3526),np.log(4.6028)
CAL={}
for D in ('D4','D5','D6'):
    h=fits.open(S+'spx/full_%s.fits'%D); e=h['EPSF'].data; w=h['WCS-WAVE'].data
    from scipy.interpolate import RectBivariateSpline
    CAL[D]=dict(xc=e['XCENTER'].astype(float),yc=e['YCENTER'].astype(float),P=[spline_filter(p/p.sum()*25,order=3) for p in e['EPSF']],wv=RectBivariateSpline(w['Y'][0].astype(float),w['X'][0].astype(float),w['VALUES'][0][:,:,0].astype(float),kx=1,ky=1))
def ev(D,x,y,dx,dy,fx=1,fy=1):
    c=CAL[D]; i=int(np.argmin((c['xc']-x)**2+(c['yc']-y)**2)); return map_coordinates(c['P'][i],[fy*dy*5+16,fx*dx*5+16],order=3,mode='constant',prefilter=False)
def sed(f1,f2,l):
    f1,f2=np.maximum(f1,1e-4),np.maximum(f2,1e-4); a=np.clip((np.log(f2)-np.log(f1))/(L2-L1),-3.2,2.5); return np.exp(np.log(f1)+a*(np.log(l)-L1))
refs=[k for k in range(len(ids)) if kind[k]==2]
def image(f,flip=(1,1),only=None):
    D=os.path.basename(f)[-7:-5]; h=fits.open(f,ignore_missing_simple=True); H1=h[1].header; a=h[1].data.astype(float); fl=h[2].data; a[(fl&BAD)!=0]=np.nan; w=WCS(H1); mjd=H1['MJD-AVG']; dt=2000+(mjd-51544.5)/365.25-2017.5
    ra=g.ra+(g.pmra.fillna(0)*dt/3.6e6)/np.cos(np.radians(g.dec)); de=g.dec+g.pmdec.fillna(0)*dt/3.6e6; XY=np.array(w.all_world2pix(ra,de,0)).T; ox,oy=1-H1['CRPIX1A'],1-H1['CRPIX2A']
    cd=w.pixel_scale_matrix; om=abs(np.linalg.det(cd))*(np.pi/180)**2; a*=om*1e9      # MJy/sr -> mJy per pixel
    ny,nx=a.shape
    def patch(x,y,r):
        X0,Y0=int(round(x)),int(round(y)); q=int(r)+1; ys,xs=np.mgrid[Y0-q:Y0+q+1,X0-q:X0+q+1]; k=(np.hypot(xs-x,ys-y)<r)&(xs>=0)&(ys>=0)&(xs<nx)&(ys<ny); return ys[k],xs[k]
    sh=np.zeros(2); chi=[]
    for it in range(3 if only is None else 0):                      # frame shift from isolated bright stars
        dd=[]; chi=[]
        for k in refs:
            x,y=XY[ids[k]]+sh; ys,xs=patch(x,y,2.6); 
            if len(ys)<18: continue
            v=a[ys,xs]; u=np.isfinite(v)
            if u.mean()<0.9: continue
            xs,ys,v=xs[u],ys[u],v[u]; p=lambda ax,ay:ev(D,x+ox,y+oy,xs-ax,ys-ay,*flip); p0=p(x,y); A=np.c_[p0,(p(x+.1,y)-p(x-.1,y))/.2,(p(x,y+.1)-p(x,y-.1))/.2,np.ones(len(v))]; q=np.linalg.lstsq(A,v,rcond=None)[0]
            if q[0]<=0: continue
            dd.append(q[1:3]/q[0]); chi.append(np.std(v-A@q)/q[0])
        if len(dd)<5: return None
        sh+=np.clip(np.median(dd,0),-1,1)
    out=[]
    for k in range(len(ids)):
        if only is not None and k not in only: continue
        if kind[k]>1 or not np.isfinite(sc['star'][k]['F1']+sc['star'][k]['F2']) or sc['star'][k]['F1']<=0 or sc['star'][k]['F2']<=0: continue
        i=ids[k]; x,y=XY[i]+sh; ys,xs=patch(x,y,3.3)
        if len(ys)<28: continue
        v=a[ys,xs]; u=np.isfinite(v)
        if u.mean()<0.8 or np.isnan(v[np.hypot(xs-x,ys-y)<0.9]).any(): continue
        xs,ys,v=xs[u],ys[u],v[u]; lam=float(CAL[D]['wv'](y+oy+1,x+ox+1)[0,0]); nb=np.zeros(len(v)); s=sc['star'][k]
        for j in T.query_ball_point(X[i]*3600,46):
            if j==i or j in s['inner'] or (kind[k]==1 and not sc['bright'][j]): continue
            if j in s['nb1']: f=sed(s['nb1'][j],s['nb2'].get(j,s['nb1'][j]/1.8),lam)
            elif ew1[j]<ew1[i]+5.5: f0=309.54e3*10**(-0.4*ew1[j]); f=sed(f0,f0/1.8,lam)
            else: continue
            px,py=XY[j]+sh; nb+=f*ev(D,px+ox,py+oy,xs-px,ys-py,*flip)
        p=ev(D,x+ox,y+oy,xs-x,ys-y,*flip); A=np.c_[p,np.ones(len(v))]; F0=sed(s['F1'],s['F2'],lam); wt=1/np.sqrt(0.02**2+(0.05*(p*F0+np.abs(nb)))**2)
        q=np.linalg.lstsq(A*wt[:,None],(v-nb)*wt,rcond=None)[0]; r=v-nb-A@q; bad=np.abs(r*wt)>5*max(1.48*np.median(np.abs(r*wt)),0.3)
        if bad.any() and (~bad).sum()>12: q=np.linalg.lstsq((A*wt[:,None])[~bad],((v-nb)*wt)[~bad],rcond=None)[0]; r=(v-nb-A@q)[~bad]; p=p[~bad]
        n=1.25*np.median(np.abs(r))*1.2; out.append((k,D,mjd,lam,q[0],n/np.sqrt((p**2).sum()-p.sum()**2/len(p)),F0,(nb*p[:1].size).sum(),bad.sum()))
    return out,sh,(np.median(chi) if chi else 0.)
if __name__=='__main__':
    fs=sorted(glob.glob(S+'spx/2*.part'))
    if '--flip' in sys.argv:
        for D in ('D4','D5','D6'):
            for fl in ((1,1),(-1,1),(1,-1),(-1,-1)):
                q=[image(f,fl) for f in [f for f in fs if D+'.part' in f][:60:12]]; print(D,fl,np.round([z[2] for z in q if z],4))
        sys.exit()
    rows=[]
    for n,f in enumerate(fs+sorted(glob.glob(S+'spx3/2*.part'))):
        try: z=image(f,only=(2,) if 'spx3' in f else None)
        except Exception as e: print('ERR',f[-25:],repr(e)[:100]); continue
        if z is None: print('few refs',f[-25:]); continue
        rows+=z[0]
        if n%30==0: print(n,f[-25:],'shift',np.round(z[1],2),'resid %.4f'%z[2],len(z[0]),flush=True)
    pd.DataFrame(rows,columns='k det mjd lam F e F0 nb nbad'.split()).to_csv(H+'data/spherex_points.csv',index=False); print('RESULT',len(rows))
