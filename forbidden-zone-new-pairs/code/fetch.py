"""Fetches everything the programs need from Zenodo, by ranged requests (at most two at a time, with pauses). Nothing of it is part of this package.
  python fetch.py samples [pe|pe2|pe_old|pe_newlow]   posterior samples of the events in data/sources.csv (column rows_used: every row for the 42 heavy pairs, else blocks of 500 rows spread evenly over the file)
  python fetch.py injections                          40 evenly spread blocks of the O4 injection set (doi 10.5281/zenodo.22286580)
  python fetch.py fits                                the fits released by Tong et al. (doi 10.5281/zenodo.18222409)
Files go to the folder FZ_WORK, else work/ inside this package. About 2.5 GB are read, 0.1 GB kept."""
import sys,os,io,csv,time,struct,zlib,hashlib,urllib.request,numpy as np
P=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; W=os.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'
class Remote(io.RawIOBase):
    def __init__(s,u,K=1<<20): s.u=u; s.K=K; s.c={}; s.p=0; s.t=0; s.size=int(s.get(0,K-1)[1].split('/')[1])
    def get(s,a,b):
        for k in range(6):
            time.sleep(max(0,s.t+2-time.time()))
            try:
                q=urllib.request.urlopen(urllib.request.Request(s.u,headers={'User-Agent':'python-client','Range':'bytes=%d-%d'%(a,b)}),timeout=120); d=q.read(); s.t=time.time()
                if q.status!=206: raise IOError('no ranged answer')
                return d,q.headers['Content-Range']
            except Exception as e: err=e; s.t=time.time(); time.sleep(90 if '429' in str(e) else 10)
        raise err
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.p
    def seek(s,o,w=0): s.p=o if w==0 else s.p+o if w==1 else s.size+o; return s.p
    def readinto(s,b):
        n=min(len(b),s.size-s.p); o=0
        while o<n:
            i=s.p//s.K; j=s.p%s.K
            if i not in s.c:
                if len(s.c)>12: s.c.pop(next(iter(s.c)))
                s.c[i]=s.get(i*s.K,min(s.size,(i+1)*s.K)-1)[0]
            d=s.c[i][j:j+n-o]; b[o:o+len(d)]=d; o+=len(d); s.p+=len(d)
        return o
def rows(f0,d,cols,parts):
    off=d.id.get_offset(); I=d.dtype.itemsize; o=[]
    for a,m in parts: x=np.frombuffer(f0.get(off+a*I,off+(a+m)*I-1)[0],dtype=d.dtype) if off is not None and d.chunks is None else d[a:a+m]; assert len(x)==m; o.append(np.stack([np.asarray(x[c],float) for c in cols]))
    return np.concatenate(o,1)
def one(r):
    import h5py; o=W+f"{r['folder']}/{r['event']}.npz"
    if os.path.exists(o): return 1
    try:
        f0=Remote(r['url']); d=h5py.File(f0,'r')[r['table']]['posterior_samples']; N=len(d); B=int(r['rows_used'].split()[0]) if r['rows_used']!='all' else 0; st=max(1,(8<<20)//d.dtype.itemsize); C=['mass_1_source','mass_2_source','redshift','chi_eff']
        X=rows(f0,d,C,[(a,min(st,N-a)) for a in range(0,N,st)] if not B or N<=B*500 else [(int(i*(N-500)/(B-1)),500) for i in range(B)]).astype(np.float32); assert np.isfinite(X[:3]).all()
        np.savez(o[:-4]+'.part.npz',**dict(zip(('m1','m2','z','chi'),X)),wf=r['table'],n=N); os.rename(o[:-4]+'.part.npz',o); print(r['folder'],r['event'],r['table'],N,X.shape[1],flush=True); return 1
    except Exception as e: print('FAILED',r['folder'],r['event'],type(e).__name__,str(e)[:90],flush=True); return 0
def samples(which):
    # two requests at a time; the events whose every row is read come first
    from concurrent.futures import ThreadPoolExecutor; T=[r for r in csv.DictReader(open(P+'data/sources.csv')) if not which or r['folder']==which]; T.sort(key=lambda r:r['rows_used']!='all'); [os.makedirs(W+r['folder'],exist_ok=True) for r in T]
    with ThreadPoolExecutor(2) as p: k=sum(p.map(one,T))
    print('files',k,'of',len(T)); sys.exit(k!=len(T))
def injections():
    import h5py; r=Remote('https://zenodo.org/records/22286580/files/samples-rpo4abc-1366933504-81649152.hdf',2**21); f=h5py.File(r,'r'); d=f['events']; n=len(d); m=2**22//d.dtype.itemsize
    C=['mass1_source','mass2_source','z','chi_eff','time_geocenter','weights','lnpdraw_mass1_source','lnpdraw_mass2_source_GIVEN_mass1_source','lnpdraw_z','gstlal_far','mbta_far','pycbc_far','cwb-bbh_far','snr_net']+['lnpdraw_spin%d_%s'%(i,k) for i in(1,2) for k in('magnitude','polar_angle')]
    O=rows(r,d,C,[(int(b*(n-m)/39),m) for b in range(40)]).T; np.savez(W+'inj.npz',x=O,cols=C,nrows=len(O),ntot=n,total_generated=f.attrs['total_generated'],T=f.attrs['total_analysis_time']); print('injections',O.shape)
def fits():
    r=Remote('https://zenodo.org/records/18222409/files/results.zip'); d=r.get(r.size-70000,r.size-1)[0]; j=d.rfind(b'PK\x06\x06'); sz,off=struct.unpack('<QQ',d[j+40:j+56]); c=r.get(off,off+sz-1)[0]; p=0; L={}; os.makedirs(W+'fits',exist_ok=True)
    while c[p:p+4]==b'PK\x01\x02':
        m,cs,us,nl,el,cl=struct.unpack('<H8xIIHHH',c[p+10:p+34]); lo,=struct.unpack('<I',c[p+42:p+46]); nm=c[p+46:p+46+nl].decode(); ex=c[p+46+nl:p+46+nl+el]; q=0
        while q+4<=len(ex):
            t,s=struct.unpack('<HH',ex[q:q+4])
            if t==1: v=list(struct.unpack('<%dQ'%(s//8),ex[q+4:q+4+s//8*8])); us=v.pop(0) if us==0xffffffff else us; cs=v.pop(0) if cs==0xffffffff else cs; lo=v.pop(0) if lo==0xffffffff else lo
            q+=4+s
        L[nm]=(m,cs,us,lo); p+=46+nl+el+cl
    for l in open(P+'data/fits_used.csv').read().split('\n')[1:]:
        if not l: continue
        name,member,sha=l.split(','); m,cs,us,lo=L[member]; h=r.get(lo,lo+29)[0]; nl,el=struct.unpack('<HH',h[26:30]); a=lo+30+nl+el; d=b''.join(r.get(x,min(x+2**23,a+cs)-1)[0] for x in range(a,a+cs,2**23)); d=zlib.decompress(d,-15) if m==8 else d; assert len(d)==us and hashlib.sha256(d).hexdigest()==sha,name; open(W+'fits/'+name,'wb').write(d); print(name,us,'checksum right',flush=True)
if __name__=='__main__':
    os.makedirs(W,exist_ok=True); a=sys.argv[1:] or ['samples']; dict(samples=lambda:samples(a[1] if len(a)>1 else None),injections=injections,fits=fits)[a[0]]()
