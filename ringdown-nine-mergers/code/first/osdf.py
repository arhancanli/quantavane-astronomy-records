# reads slices of GWOSC open strain through OSDF (the access route GWOSC names as preferred), by HTTP range requests
import io,os,ssl,time,json,sys,urllib.request,subprocess
import numpy as np,h5py,certifi
CTX=ssl.create_default_context(cafile=certifi.where()); BASE='https://osdf-director.osg-htc.org/gwdata/'
class RF(io.RawIOBase):
    def __init__(s,url,block=1<<20):
        s.b=block; s.c={}; s.p=0; s.n=0; s.req=0
        r=s._open(url,0,0); s.url=r.geturl(); s.size=int(r.headers['Content-Range'].split('/')[1]); r.read()
    def _open(s,u,a,b):
        for k in range(5):
            try: return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client','Range':f'bytes={a}-{b}'}),context=CTX,timeout=60)
            except Exception as e: err=e; time.sleep(2+3*k)
        raise err
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.p
    def seek(s,o,w=0): s.p={0:0,1:s.p,2:s.size}[w]+o; return s.p
    def _blk(s,i):
        if i not in s.c:
            a=i*s.b; e=min(s.size,a+s.b)-1; d=b''; tries=0
            while len(d)<e-a+1:
                try: d+=s._open(s.url,a+len(d),e).read()
                except __import__('http.client').client.IncompleteRead as x: d+=x.partial
                except Exception: time.sleep(2)
                tries+=1
                if tries>12: raise IOError('range read failed')
            s.c[i]=d; s.n+=e-a+1; s.req+=tries
        return s.c[i]
    def readinto(s,buf):
        n=min(len(buf),s.size-s.p); o=0
        while o<n:
            i,r=divmod(s.p,s.b); d=s._blk(i)[r:r+n-o]; buf[o:o+len(d)]=d; o+=len(d); s.p+=len(d)
        return o
RUNS=[('O1',1126051217,1137254417,'O1/strain.4k/hdf.v1','LOSC_4_V1'),('O2',1164556817,1187733618,'O2/strain.4k/hdf.v1','GWOSC_O2_4KHZ_R1'),('O3a',1238166018,1253977218,'O3a/strain.4k/hdf.v1','GWOSC_O3a_4KHZ_R1'),('O3b',1256655618,1269363618,'O3b/strain.4k/hdf.v1','GWOSC_O3b_4KHZ_R1'),('O4a',1368195220,1389456018,'O4a/O4a_4KHZ_R1/STRAIN_HDF','GWOSC_O4a_4KHZ_R1'),('O4b',1396417050,1422118818,'O4b/O4b_4KHZ_R1/STRAIN_HDF','GWOSC_O4b_4KHZ_R1'),('O4c',1422118818,1447516818,'O4c/O4c_4KHZ_R1/STRAIN_HDF','GWOSC_O4c_4KHZ_R1')]
def path(gps,ifo):
    for r,a,b,d,t in RUNS:
        if a<=gps<b:
            s=int(gps)//4096*4096; q=int(s)//(1<<20)*(1<<20); return f'{d}/{ifo}/{q}/{ifo[0]}-{ifo}_{t}-{s}-4096.hdf5',s
def fetch(name,gps,ifo,half=256,out='data/strain'):
    fn=f'{out}/{name}_{ifo}.npz'
    if os.path.exists(fn): return 'have'
    p,s=path(gps,ifo); f=RF(BASE+p); h=h5py.File(f,'r'); d=h['strain/Strain']; n=d.shape[0]; fs=n//4096
    a=int(max(0,(np.floor(gps)-half-s)*fs)); b=int(min(n,(np.floor(gps)+half-s)*fs)); x=d[a:b]; dq=h['quality/simple/DQmask'][a//fs:b//fs]
    os.makedirs(out,exist_ok=True); np.savez(fn,x=x.astype(np.float64),t0=s+a/fs,fs=fs,dq=dq); return f'ok {f.n/1e6:.1f} MB {f.req} req nan={np.isnan(x).mean():.3f} dqmin={dq.min()} t0-gps={s+a/fs-gps:.1f} len={len(x)/fs}'
if __name__=='__main__':
    for a in sys.argv[1:]:
        n,g,i=a.split(','); 
        try: print(n,i,fetch(n,float(g),i),flush=True)
        except Exception as e: print(n,i,'FAIL',repr(e)[:200],flush=True)
