# KOI-7151 (KIC 9266285): which pixel darkens every 5.6139 d? and does the star itself move with that period?
import urllib.request,re,os,sys,json,csv,numpy as np; sys.path.insert(0,'code'); from astropy.io import fits; from np_samp import *
B='https://stpubdata.s3.amazonaws.com/'; g=lambda u: urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research-script'}),timeout=90).read()
k=re.findall(r'<Key>([^<]+)</Key><.*?<Size>(\d+)</Size>',re.sub(r'\n','',g(B+'?list-type=2&prefix=kepler/public/target_pixel_files/0092/009266285/').decode())); L=[(a,int(b)) for a,b in k if 'lpd-targ' in a]; print('quarters',len(L),'MB',round(sum(b for a,b in L)/1e6,1))
P,T0=5.6138696,2454965.572026-2454833
import io
from astropy.wcs import WCS
for a,b in L[2:14:3]:
    f='data/kep/'+os.path.basename(a)
    if not os.path.exists(f): open(f,'wb').write(g(B+a))
    h=fits.open(f); d=h[1].data; ok=(d['QUALITY']==0)&np.isfinite(d['TIME']); t=d['TIME'][ok]; F_=d['FLUX'][ok].astype(float); ap=h[2].data; ph=((t-T0)/P+.5)%1-.5
    lc=np.nansum(np.where(ap&2,F_,0),axis=(1,2)); inn=abs(ph*P)<.05; out=(abs(ph*P)>.25)&(abs(ph*P)<.7); 
    dif=np.zeros(F_.shape[1:]); w=0; dep=[]
    for c in np.unique(np.round((t-T0)/P)):
        m=np.round((t-T0)/P)==c
        if (m&inn).sum()>=2 and (m&out).sum()>=8: di=np.nanmedian(F_[m&out],0)-np.nanmean(F_[m&inn],0); dif+=di; w+=1; dep.append(1-np.nanmean(lc[m&inn])/np.nanmedian(lc[m&out]))
    dif/=max(w,1); im=np.nanmedian(F_[out],0); y,x=np.mgrid[:im.shape[0],:im.shape[1]]; W=WCS(h[1].header,keysel=['pixel'],naxis=2) if False else None
    H=h[1].header; ra0,de0=h[0].header['RA_OBJ'],h[0].header['DEC_OBJ']; crp=(H['1CRPX5'],H['2CRPX5']); pc=np.array([[H['11PC5'],H['12PC5']],[H['21PC5'],H['22PC5']]])*np.array([[H['1CDLT5']],[H['2CDLT5']]])
    def cen(I):
        J=np.where(np.isfinite(I)&(I>.15*np.nanmax(I)),I,0); return (J*x).sum()/J.sum()+1,(J*y).sum()/J.sum()+1
    sky=lambda c: pc@np.array([c[0]-crp[0],c[1]-crp[1]])*3600+np.array([(H['1CRVL5']-ra0)*3600*np.cos(np.radians(de0)),(H['2CRVL5']-de0)*3600]); mx=np.unravel_index(np.nanargmax(dif),dif.shape); mi=np.unravel_index(np.nanargmax(im),im.shape)
    print(os.path.basename(a)[14:31],'eclipses',w,'depth in aperture %.3f'%np.median(dep),'size',im.shape,'star peak',mi,'centre E,N %.1f %.1f arcsec'%tuple(sky(cen(im))),'| darkening peak',mx,'centre E,N %.1f %.1f arcsec'%tuple(sky(cen(dif))),'aperture pixels',int((ap&2>0).sum()))
    if a==L[2][0]: np.set_printoptions(linewidth=150,suppress=True,precision=0); print('star image\n',np.round(im)); print('darkening\n',np.round(dif,1))
# velocities at the eclipse period
vis,el,Bt=load(); s='2107203009456314496'; t=Bt[s]; v,jd,sg,V=visits(vis,t['ap']); p=Post(el[(s,t['st'])],jd,V,sg); M,_=p.m(np.zeros((1,p.d))); S=json.load(open('data/samp_A.json'))[s]['sgn']; ph=2*np.pi*((jd-2454965.572)/P); A=np.c_[np.ones(len(V)),S*M[0],-np.sin(ph)]; Wt=1/sg**2; C=np.linalg.inv(A.T@(A*Wt[:,None])); b=C@(A.T@(Wt*V)); print('APOGEE, orbit plus circular 5.614 d signal in phase with the eclipse: f %.2f+-%.2f, K(5.6 d) %.3f+-%.3f km/s'%(b[1],C[1,1]**.5,b[2],C[2,2]**.5),'phases',np.sort(np.round(ph/2/np.pi%1,2)))
sys.path.insert(0,'PATH_TO_TAP_HELPER'); from tapr import q
print(q("select source_id,ra,dec,phot_g_mean_mag,parallax,distance(point(284.310446,45.769543),point(ra,dec))*3600 as d from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle(284.310446,45.769543,0.0085)) order by d",60,3,90))
