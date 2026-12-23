"""Remote zip reader by HTTP range (zenodo files), 10 s between requests as robots.txt asks."""
import io,sys,time,zipfile,urllib.request
_last=[0.]
class R(io.RawIOBase):
    def __init__(s,url,size,block=1<<20): s.u=url;s.n=size;s.p=0;s.b=block;s.c={}
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.p
    def seek(s,o,w=0): s.p={0:o,1:s.p+o,2:s.n+o}[w]; return s.p
    def _get(s,a,b):
        time.sleep(max(0,10-(time.time()-_last[0])))
        for k in range(3):
            try:
                r=urllib.request.urlopen(urllib.request.Request(s.u,headers={'User-Agent':'python-client','Range':f'bytes={a}-{b-1}'}),timeout=120)
                assert r.status==206,r.status
                d=r.read(); _last[0]=time.time(); return d
            except Exception as e:
                print('retry',e,file=sys.stderr); time.sleep(15)
        raise IOError('no')
    def fill(s,a,b):  # one request for a big span
        d=s._get(a,min(b,s.n)); 
        s.c={'span':(a,d)}
    def read(s,n=-1):
        if n<0: n=s.n-s.p
        n=min(n,s.n-s.p)
        if n<=0: return b''
        if 'span' in s.c:
            a,d=s.c['span']
            if a<=s.p and s.p+n<=a+len(d): o=d[s.p-a:s.p-a+n]; s.p+=n; return o
        a=s.p; s.fill(a,a+max(n,s.b)); a,d=s.c['span']; o=d[:n]; s.p+=len(o); return o
    def readinto(s,b): d=s.read(len(b)); b[:len(d)]=d; return len(d)
def openzip(rec,name,size,tail=1<<20):
    f=R(f'https://zenodo.org/records/{rec}/files/{name}?download=1',size)
    f.fill(max(0,size-tail),size); return f,zipfile.ZipFile(f)
if __name__=='__main__':
    rec,name,size=sys.argv[1],sys.argv[2],int(sys.argv[3])
    f,z=openzip(rec,name,size)
    for i in z.infolist(): print(i.file_size,i.compress_size,i.compress_type,i.header_offset,i.filename)
