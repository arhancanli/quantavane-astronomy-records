"""SPHEREx 2025-26 light of TYC 3137-2851-1 against its quiet spectrum (2MASS and AllWISE 2010), each picture tied to isolated field stars of the same small picture."""
import json,os,csv,io,glob,sys,numpy as np,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from scipy.interpolate import RegularGridInterpolator as RG
W='spx/'; ra,de=299.58164,37.85276; WV={}
for f in glob.glob(W+'wave_*.bin'):
    b=open(f,'rb').read(); p=fits.PrimaryHDU(); q=io.BytesIO(); p.writeto(q); w=fits.open(io.BytesIO(q.getvalue()+b))[1].data; WV[f[-6:-4]]=(w['X'][0].astype(float),w['Y'][0].astype(float),w['VALUES'][0][:,:,0].astype(float))
lam=np.array([1.662,2.159,3.353,4.603]); z0=np.array([1024.,666.7,309.54,171.787])*1e3; BAD=sum(1<<b for b in (0,1,2,6,7,9,10,11,14,15,17,19)); O=[]
A=[r for r in csv.DictReader(open('aw_J195819.csv')) if r['w2mpro'] and r['k_m_2mass'] and r['h_m_2mass']]; P=np.array([[float(r[k]) for k in ('ra','dec','h_m_2mass','k_m_2mass','w1mpro','w2mpro')] for r in A]); cd=np.cos(np.radians(de)); sep=np.hypot((P[:,None,0]-P[None,:,0])*cd,P[:,None,1]-P[None,:,1])*3600; t=np.argmin(np.hypot((P[:,0]-ra)*cd,P[:,1]-de)); print('target W1 W2',P[t,4:],'H K',P[t,2:4])
iso=[k for k in range(len(P)) if k!=t and P[k,4]<12.6 and P[k,4]>8.5 and abs(P[k,4]-P[k,5])<.2 and all(sep[k,j]>20 or P[j,4]>P[k,4]+2.2 for j in range(len(P)) if j!=k) and sep[k,t]>25]; nb=[j for j in range(len(P)) if j!=t and sep[t,j]<26]; print('field stars',len(iso),[round(P[k,4],1) for k in iso],'neighbours (arcsec, W1)',[(round(float(sep[t,j]),1),P[j,4]) for j in nb]); ap=1.5
used=0; S_=[]
for f in sorted(glob.glob(W+'*.part')):
    D=f[-7:-5]
    if D not in WV: continue
    try: h=fits.open(io.BytesIO(open(f,'rb').read()),ignore_missing_end=True,ignore_missing_simple=True); H=h[1].header; im=h[1].data.astype(float); fl=h[2].data; im[(fl&BAD)!=0]=np.nan; w=WCS(H)
    except Exception: continue
    xy=np.array(w.all_world2pix(P[:,0],P[:,1],0)).T; yy,xx=np.mgrid[:im.shape[0],:im.shape[1]]; X,Y,V=WV[D]; o=(1-H['CRPIX1A']+xy[t,0],1-H['CRPIX2A']+xy[t,1]) if 'CRPIX1A' in H else (xy[t,0],xy[t,1]); l=float(RG((Y,X),V,bounds_error=False,fill_value=None)([[o[1]+1,o[0]+1]])[0]); pr=np.array([np.exp(np.interp(np.log(l),np.log(lam),np.log(z0*10**(-.4*P[k,2:6])))) for k in range(len(P))])
    def phot(x,y):
        r=np.hypot(xx-x,yy-y); m=r<ap; an=(r>3.5)&(r<7)
        if m.sum()<5 or not np.isfinite(im[m]).all() or np.isfinite(im[an]).sum()<40: return np.nan
        return (im[m]-np.nanmedian(im[an])).sum()
    F=np.array([phot(*xy[k]) for k in [t]+iso]); g=[]
    for k in range(len(iso)+1):                                                      # share of each neighbour's light in the aperture, from the shape of the field stars
        me=([t]+iso)[k]; add=0
        for j in range(len(P)):
            if j==me or sep[me,j]>26: continue
            q=[phot(xy[i,0]-(xy[j,0]-xy[me,0]),xy[i,1]-(xy[j,1]-xy[me,1]))/F[n+1] for n,i in enumerate(iso) if np.isfinite(F[n+1]) and i!=me]; q=[z for z in q if np.isfinite(z)]
            if len(q)>1: add+=np.clip(np.median(q),0,1)*pr[j]
        g.append(add)
    pred=np.array([pr[k] for k in [t]+iso])+np.array(g); R=F/pred
    if np.isfinite(R[0]) and np.isfinite(R[1:]).sum()>=3:
        S_.append([l,2000+(float(H['MJD-AVG'])-51544.5)/365.25]+[(R[i]/np.nanmedian(np.delete(R[1:],i-1))-1) if np.isfinite(R[i]) else np.nan for i in range(1,len(R))]); c=np.nanmedian(R[1:]); rest=[(R[i]/np.nanmedian(np.delete(R[1:],i-1))-1) for i in range(1,len(R)) if np.isfinite(R[i])]; O.append((2000+(float(H['MJD-AVG'])-51544.5)/365.25,l,(R[0]/c-1)*pred[0]/pr[t],float(np.median(np.abs(rest))*1.48),g[0]/pr[t])); used+=1
O=np.array(O); print('pictures used',used,'neighbour light in the aperture %.0f%%'%(100*np.median(O[:,4]))); np.savetxt('spx_out.csv',O,delimiter=',',header='year,wavelength_um,rise,field_scatter,neighbour_share',comments='',fmt='%.4f')
for lo,hi in ((2025,2025.75),(2025.75,2027.1),(2025,2027.1)):
    for a,b in ((2.4,3.0),(3.0,3.8),(3.8,4.2),(4.2,5.05)):
        z=O[(O[:,0]>=lo)&(O[:,0]<hi)&(O[:,1]>=a)&(O[:,1]<b)]
        if len(z)>2: print('%.2f-%.2f um %.1f-%.1f n %d  rise %+.1f%% +- %.1f  (scatter of field stars in one picture %.0f%%)'%(z[:,0].min(),z[:,0].max(),a,b,len(z),100*np.median(z[:,2]),125.33*1.4826*np.median(abs(z[:,2]-np.median(z[:,2])))/np.sqrt(len(z)),100*np.median(z[:,3])))

S_=np.array(S_); import json; out={}
for a,b in ((2.4,3.0),(3.0,3.8),(3.8,4.2),(4.2,5.05)):
    m=(S_[:,0]>=a)&(S_[:,0]<b); q=[100*np.nanmedian(S_[m,2+k]) for k in range(len(iso)) if np.isfinite(S_[m,2+k]).sum()>4]; z=O[(O[:,1]>=a)&(O[:,1]<b)]; r=100*np.median(z[:,2]); out['%.1f'%a]=dict(rise=r,err=125.33*1.4826*np.median(abs(z[:,2]-np.median(z[:,2])))/np.sqrt(len(z)),n=len(z),star_scatter=float(np.std(q)),n_stars=len(q)); print('um %.1f-%.1f  target %+.1f; field stars treated in the same way: %s  -> star to star scatter %.1f'%(a,b,r,' '.join('%+.0f'%x for x in q),np.std(q)))
out['first']=O[:,0].min(); out['last']=O[:,0].max(); out['pictures']=len(O); json.dump(out,open('spx_sum.json','w'))
