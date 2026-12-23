"""Program A, step 1: light curves of the star from the public TESS full-frame image cubes (only the needed bytes are read).
For each of 7 x 7 pixels the running mean of about one hour is taken out, then the pixels are added with weights (star profile / noise^2).
Writes data/curve_a_sNNN.csv: time (BJD_TDB - 2457000), flux about its one-hour mean (electrons per second).
Cube file: extension 1 = pictures (FITS axes: 2, times, columns, rows), extension 2 = one table row per frame with the frame's header.
usage: python a_curves.py [sector ...]"""
import urllib.request,re,os,sys,time,numpy as np,warnings
from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import uniform_filter1d
warnings.simplefilter('ignore'); H=os.path.dirname(os.path.abspath(__file__)); D=os.path.join(H,'..','data','')
RA,DE=109.238631,-37.473775; SECT={7:(3,1),33:(3,1),34:(3,2),61:(3,2),87:(3,1),88:(3,2),109:(3,3),110:(3,2)}; N=7; GOT=[0]
def get(u,a,b,n=6):
    for k in range(n):
        try:
            x=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client','Range':'bytes=%d-%d'%(a,b)}),timeout=90).read(); GOT[0]+=len(x)
            if len(x)==b-a+1: return x
            err=OSError('short read %d'%len(x))
        except Exception as e: err=e
        time.sleep(2*(k+1))
    raise err
def block(b,o):
    t=''
    while True:
        c=b[o:o+2880].decode('latin1'); t+=c; o+=2880
        if re.search(r'END {77}',c) or len(c)<2880: return fits.Header.fromstring(t),o
def head(sec,cam,ccd):
    u='https://stpubdata.s3.us-east-1.amazonaws.com/tess/public/mast/tess-s%04d-%d-%d-cube.fits'%(sec,cam,ccd); b=get(u,0,28799); h0,o=block(b,0); h1,o=block(b,o); nx=[h1['NAXIS%d'%i] for i in range(1,5)]; size=4*int(np.prod(nx,dtype='i8')); tab=o+(size+2879)//2880*2880
    ht,ot=block(get(u,tab,tab+86399),0); off=0; L={}
    for i in range(1,ht['TFIELDS']+1):
        q=ht['TFORM%d'%i]; k=int(re.match(r'\d*',q)[0] or 1); c=re.sub(r'\d','',q)[0]; s=k*dict(A=1,D=8,E=4,J=4,I=2,L=1,K=8,B=1)[c]; L[ht['TTYPE%d'%i]]=(off,s,c); off+=s
    return dict(u=u,data=o,nx=nx,tab=tab+ot,w=ht['NAXIS1'],n=ht['NAXIS2'],L=L)
def place(m):
    """pixel of the star from the pointing solution of a frame near the middle of the sector"""
    for part in (.5,.45,.4,.55,.3,.6):
        r=get(m['u'],m['tab']+int(m['n']*part)*m['w'],m['tab']+(int(m['n']*part)+1)*m['w']-1); h=fits.Header()
        for a,(o,s,c) in m['L'].items():
            if re.match(r'(CTYPE|CRVAL|CRPIX|CD\d|CUNIT|A_|B_|AP_|BP_|WCSAXES|RADESYS|EQUINOX)',a):
                v=r[o:o+s]
                try: h[a]=v.decode('latin1').strip() if c=='A' else np.frombuffer(v,{'D':'>f8','E':'>f4','J':'>i4','I':'>i2','K':'>i8'}[c])[0].item()
                except Exception: pass
        try:
            x,y=[float(v) for v in WCS(h).all_world2pix(RA,DE,0)]
            if 4<x<m['nx'][2]-5 and 4<y<m['nx'][3]-5: return x,y
        except Exception: continue
    raise RuntimeError('no pointing solution')
def times(m):
    """middle of each frame, spacecraft clock (barycentre term of the file taken out); only sparse table rows are read, a stretch whose ends fit the cadence has no gap"""
    L,w,K=m['L'],m['w'],{}
    def one(k):
        if k not in K: r=get(m['u'],m['tab']+k*w,m['tab']+(k+1)*w-1); g=lambda c: np.frombuffer(r[L[c][0]:L[c][0]+L[c][1]],'>f8' if L[c][2]=='D' else '>f4')[0].item(); K[k]=(g('TSTART')+g('TSTOP'))/2-g('BARYCORR')
        return K[k]
    n=m['n']; c=np.median(np.diff([one(n//2+i) for i in range(-2,3)])); T=np.full(n,np.nan); st=[(a,min(a+800,n-1)) for a in range(0,n-1,800)]
    while st:
        a,b=st.pop(); ta,tb=one(a),one(b)
        if abs(tb-ta-(b-a)*c)<.25*c or b-a==1: T[a:b+1]=np.linspace(ta,tb,b-a+1)
        else: h=(a+b)//2; st+=[(a,h),(h,b)]
    return T
def bary(t):
    from astropy.time import Time; from astropy.coordinates import SkyCoord,EarthLocation; import astropy.units as u; from astropy.utils import iers; iers.conf.auto_download=False
    k=np.linspace(np.nanmin(t),np.nanmax(t),60); q=Time(k+2457000.,format='jd',scale='tdb',location=EarthLocation.from_geocentric(0,0,0,unit='m')); return t+np.interp(t,k,q.light_travel_time(SkyCoord(RA,DE,unit='deg')).to_value('day'))
def highpass(t,f,win=1/24.):
    c=np.median(np.diff(t)); n=max(3,int(round(win/c))|1); g=np.isfinite(f); f=np.where(g,f,0)
    for _ in range(2): s=uniform_filter1d(f*g,n,axis=0)/np.maximum(uniform_filter1d(g.astype(float),n,axis=0),1e-3); r=f-s; q=1.4826*np.nanmedian(np.abs(np.where(g,r,np.nan)),axis=0); g=g&(np.abs(r)<5*q)
    return np.where(g,r,np.nan)
def curve(sec):
    m=head(sec,*SECT[sec]); T=times(m); x,y=place(m); nT,nc=m['nx'][1],m['nx'][2]; x0,y0=int(round(x))-N//2,int(round(y))-N//2; F=np.empty((nT,N,N))
    for j in range(N): a=m['data']+8*nT*(nc*(y0+j)+x0); F[:,j,:]=np.frombuffer(get(m['u'],a,a+8*nT*N-1),'>f4').reshape(N,nT,2)[:,:,0].T
    b=np.nanpercentile(F,20,axis=(1,2)); raw=np.nanmedian(F,axis=(1,2)); ok=np.isfinite(raw)&(raw!=0)&np.isfinite(T); ok&=b<np.nanmedian(b[ok])+6*1.4826*np.nanmedian(np.abs(b[ok]-np.nanmedian(b[ok])))+20; T,F=T[ok],F[ok]
    yy,xx=np.mgrid[:N,:N]; g=np.exp(-((xx+x0-x)**2+(yy+y0-y)**2)/(2*.8**2)); g/=g.sum(); h=highpass(T,F.reshape(len(F),-1)).reshape(F.shape); h-=np.nanmedian(h,axis=(1,2))[:,None,None]; w=g/np.nanstd(h,0)**2
    a=np.nansum(h*w,axis=(1,2))/(g*w).sum(); a[np.isnan(h).sum((1,2))>10]=np.nan; k=np.isfinite(a); t,a=bary(T[k]),a[k]; k=np.abs(a-np.median(a))<6*1.4826*np.median(np.abs(a-np.median(a))); return t[k],a[k],(x,y)
if __name__=='__main__':
    for s in [int(v) for v in sys.argv[1:]] or list(SECT):
        f=D+'curve_a_s%03d.csv'%s
        if os.path.exists(f): print(s,'have'); continue
        t,a,p=curve(s); np.savetxt(f,np.c_[t,a],fmt=['%.6f','%.3f'],delimiter=',',header='bjd_tdb_minus_2457000,flux_e_per_s',comments=''); print('sector',s,'frames',len(t),'pixel %.2f %.2f'%p,'step %.1f s'%(np.median(np.diff(t))*86400),'scatter %.2f e/s'%a.std(),'read %.1f MB'%(GOT[0]/1e6),flush=True)
