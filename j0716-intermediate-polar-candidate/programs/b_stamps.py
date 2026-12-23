"""Program B, step 1: cuts 13 x 13 pixels around the star out of the public TESS full-frame image cubes, with the true time of every frame.
Only the needed bytes are read (about 80 MB for all eight sectors), with curl. Writes stamps/j0716_sNNN.npz.
usage: python b_stamps.py [sector-camera-ccd ...]   (without arguments: all eight sectors)"""
import sys,os,re,time,http.client,ssl,numpy as np,warnings
from astropy.io import fits; from astropy.wcs import WCS
warnings.simplefilter('ignore'); D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','stamps',''); os.makedirs(D,exist_ok=True)
B='https://stpubdata.s3.us-east-1.amazonaws.com/tess/public/mast/tess-s%04d-%d-%d-cube.fits'; MB=0
import subprocess
def rng(u,a,n):
    assert a>=0 and 0<n<3e6,'bad range %d %d'%(a,n)
    global MB
    for k in range(8):
        r=subprocess.run(['curl','-s','-f','-m',str(20+15*k),'-A','python-client','-r','%d-%d'%(a,a+n-1),u],capture_output=True)
        if r.returncode==0 and len(r.stdout): MB+=len(r.stdout)/1e6; return r.stdout
        time.sleep(1+k)
    raise RuntimeError('curl %d'%r.returncode)
def hdr(b,o):
    e=o
    while True:
        c=b[e:e+2880]; e+=2880
        if any(c[i:i+80].rstrip()==b'END' for i in range(0,len(c),80)) or len(c)<2880: break
    return fits.Header.fromstring(b[o:e].decode('latin1')),e
SZ=dict(A=1,D=8,E=4,J=4,I=2,K=8,L=1,B=1); DT=dict(D='>f8',E='>f4',J='>i4',I='>i2',K='>i8')
def cube(s,c,d):
    u=B%(s,c,d); b=rng(u,0,20160); h0,o=hdr(b,0); h1,o=hdr(b,o); ax=[h1['NAXIS%d'%i] for i in range(1,5)]  # FITS order
    size=4*ax[0]*ax[1]*ax[2]*ax[3]; t0=o+(size+2879)//2880*2880; b=rng(u,t0,120960); h2,p=hdr(b,0); cols={}; q=0
    for i in range(1,h2['TFIELDS']+1):
        f=h2['TFORM%d'%i].strip(); m=re.match(r'(\d*)([A-Z])',f); n=int(m[1] or 1)*SZ[m[2]]; cols[h2['TTYPE%d'%i]]=(q,n,m[2]); q+=n
    assert q==h2['NAXIS1']; return dict(u=u,d0=o,ax=ax,t0=t0+p,w=q,n=h2['NAXIS2'],cols=cols)
def val(row,cols,k):
    o,n,t=cols[k]; r=row[o:o+n]; return r.decode('latin1').strip() if t=='A' else np.frombuffer(r,DT[t])[0].item()
def run(ra,de,name,s,c,d,N=13):
    f=D+'%s_s%03d.npz'%(name,s)
    if os.path.exists(f): print(s,'have'); return
    T00=time.time(); q=cube(s,c,d); C=q['cols']; row=lambda k:rng(q['u'],q['t0']+k*q['w'],q['w']); x=y=-1
    for fr in (.5,.45,.4,.55,.3,.6,.25,.7):   # the middle frame can carry an empty pointing solution
        mid=row(int(q['n']*fr)); H=fits.Header()
        for k in C:
            if re.match(r'^(CTYPE[12]|CRVAL[12]|CRPIX[12]|CD[12]_[12]|CUNIT[12]|WCSAXES|RADESYS|EQUINOX|[AB]_ORDER|[AB]P_ORDER|[AB]P?_\d_\d)$',k):
                try: H[k]=val(mid,C,k)
                except Exception: pass
        try: x,y=[float(v) for v in WCS(H).all_world2pix(ra,de,0)]
        except Exception: continue
        if 6<x<q['ax'][2]-7 and 6<y<q['ax'][3]-7: break
    R={}
    def tt(k):
        if k not in R: r=row(k); R[k]=(val(r,C,'TSTART'),val(r,C,'TSTOP'),val(r,C,'BARYCORR'),val(r,C,'EXPOSURE'))
        return R[k]
    n=q['n']; g=lambda k:(tt(k)[0]+tt(k)[1])/2-tt(k)[2]; dt=np.median(np.diff([g(n//2+i) for i in range(4)])); T=np.full(n,np.nan); step=max(50,n//12); st=[(a,min(a+step,n-1)) for a in range(0,n-1,step)]
    while st:
        a,b=st.pop(); A,Z=g(a),g(b)
        if b-a==1 or abs(Z-A-(b-a)*dt)<.2*dt: T[a:b+1]=A+(Z-A)*np.arange(b-a+1)/(b-a)
        else: m=(a+b)//2; st+=[(a,m),(m,b)]
    print(s,'times done, rows',len(R),'%.0f s'%(time.time()-T00),flush=True); nt,nc,nr=q['ax'][1:]; x0,y0=int(round(x))-N//2,int(round(y))-N//2; F=np.empty((nt,N,N),'f4')
    for j in range(N):
        b=rng(q['u'],q['d0']+8*nt*(nc*(y0+j)+x0),8*nt*N); F[:,j,:]=np.frombuffer(b,'>f4').reshape(N,nt,2)[:,:,0].T
    e=tt(n//2); np.savez(f,t=T,F=F,x=x-x0,y=y-y0,x0=x0,y0=y0,sec=s,cam=c,ccd=d,dt=dt,exp=e[3],span=e[1]-e[0],hdr=H.tostring())
    print(s,c,d,'frames',n,'pixel %.2f %.2f'%(x,y),'dt %.2f s, TSTOP-TSTART %.2f s, EXPOSURE %.2f s'%(dt*86400,(e[1]-e[0])*86400,e[3]*86400),'TJD %.2f-%.2f'%(np.nanmin(T),np.nanmax(T)),'rows read',len(R),'MB %.0f'%MB,flush=True)
if __name__=='__main__':
    for a in sys.argv[1:] or ['7-3-1','33-3-1','34-3-2','61-3-2','87-3-1','88-3-2','109-3-3','110-3-2']:
        c=[int(v) for v in a.split('-')]
        for k in range(3):   # a frame without a pointing solution or a broken read: try again
            try: run(109.238631,-37.473775,'j0716',*c); break
            except Exception as e: print(a,'attempt',k+1,'failed',repr(e)[:200],flush=True)
