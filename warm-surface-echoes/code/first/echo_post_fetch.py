"""Joint posterior samples of final mass and spin (and the two masses, chi_eff) of the 42 mergers, read from the LVK files on Zenodo by ranged requests, 10 s apart as its robots.txt asks.
 python echo_post_fetch.py SOURCES.json OUTDIR     SOURCES.json: list of [event, url, table]"""
import sys,io,os,json,time,urllib.request,numpy as np,h5py
class Remote(io.RawIOBase):
    last=0
    def __init__(s,u,K=1<<20): s.u=u; s.K=K; s.c={}; s.p=0; s.n=0; s.size=int(s.get(0,K-1)[1].split('/')[1])
    def get(s,a,b):
        for k in range(5):
            time.sleep(max(0,Remote.last+10.2-time.time())); Remote.last=time.time()
            try:
                q=urllib.request.urlopen(urllib.request.Request(s.u,headers={'User-Agent':'python-client','Range':'bytes=%d-%d'%(a,b)}),timeout=120); d=q.read(); s.n+=1
                if q.status!=206: raise IOError('no ranged answer')
                if a//s.K*s.K==a: s.c[a//s.K]=d[:s.K]
                return d,q.headers['Content-Range']
            except Exception as e: err=e; Remote.last=time.time(); time.sleep(90 if '429' in str(e) else 15)
        raise err
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.p
    def seek(s,o,w=0): s.p=o if w==0 else s.p+o if w==1 else s.size+o; return s.p
    def readinto(s,b):
        n=min(len(b),s.size-s.p); o=0
        while o<n:
            i=s.p//s.K; j=s.p%s.K
            if i not in s.c: s.c[i]=s.get(i*s.K,min(s.size,(i+1)*s.K)-1)[0]
            d=s.c[i][j:j+n-o]; b[o:o+len(d)]=d; o+=len(d); s.p+=len(d)
        return o
C=('final_mass','final_spin','mass_1','mass_2','chi_eff')
S=json.load(open(sys.argv[1])); O=sys.argv[2]; bad=0
for n,u,t in S:
    fn=f'{O}/{n}.npz'
    if os.path.exists(fn): continue
    try:
        r=Remote(u); f=h5py.File(r,'r'); t=t if t in f else [k for k in f if k.startswith('C0')][0]; d=f[t]['posterior_samples']; N=len(d); I=d.dtype.itemsize; off=d.id.get_offset(); m=min(700,N//3); X=[]
        nm=[c if c in d.dtype.names else {'final_mass':'final_mass_non_evolved','final_spin':'final_spin_non_evolved'}.get(c,c) for c in C]
        for a in (0,(N-m)//2,N-m):
            x=np.frombuffer(r.get(off+a*I,off+(a+m)*I-1)[0],dtype=d.dtype) if off is not None and d.chunks is None else d[a:a+m]; X.append(np.stack([np.asarray(x[c],float) for c in nm]))
        X=np.concatenate(X,1); assert np.isfinite(X).all() and (X[1]>0).all() and (X[1]<1).all() and (X[0]<X[2]+X[3]).all(); np.savez(fn,url=u,table=t,**dict(zip(C,X))); q=np.percentile(X[1],[5,50,95]); w=np.percentile(X[0],[5,50,95]); print('%-18s %-22s n %d of %d requests %d | final spin %.3f (%.3f-%.3f) redshifted mass %.1f (%.1f-%.1f) %s'%(n,t,X.shape[1],N,r.n,q[1],q[0],q[2],w[1],w[0],w[2],'' if nm==list(C) else nm[:2]),flush=True)
    except Exception as e: bad+=1; print('FAILED',n,type(e).__name__,str(e)[:140],flush=True)
print('RESULT posteriors',len([x for x in os.listdir(O) if x.endswith('.npz')]),'of',len(S),'failed',bad)
