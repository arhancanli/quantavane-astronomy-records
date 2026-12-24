"""neardots: read mean BP/RP coefficients of single sources from the Gaia DR4 bulk mirror, one page prefix at a time.
usage: fetch.py IDS.txt OUT.jsonl BANDS(rp|bp|bprp) MAXMB   (IDS: one source_id per line)"""
import sys,os,json,struct,time,io; sys.path[:0]=['./']
import numpy as np, pyarrow as pa
from read_pages import T; import gaia_epoch as g
TAB='Spectroscopy/XpContinuousMeanSpectrum'; B=[0]
def get(u,a,b): d=g.get(u,(a,b)); B[0]+=len(d); return d
def levels(b,n,w):
    out=np.zeros(n,np.uint8); i=p=0
    while i<n:
        v=k=0
        while True:
            c=b[p]; p+=1; v|=(c&127)<<k; k+=7
            if c<128: break
        if v&1:
            m=(v>>1)*8; by=(v>>1)*w; bits=np.unpackbits(np.frombuffer(b[p:p+by],np.uint8),bitorder='little').reshape(-1,w); p+=by
            x=(bits*(1<<np.arange(w))).sum(1); e=min(m,n-i); out[i:i+e]=x[:e]; i+=e
        else:
            m=v>>1; e=min(m,n-i); out[i:i+e]=b[p]; p+=1; i+=e
    return out
class F:
    def __init__(s,rel,size,tab=TAB,tail=30000):
        s.u=g.B+tab+'/'+rel; s.n=size; s.t0=max(0,size-tail); s.tail=get(s.u,s.t0,size-1); n=struct.unpack('<I',s.tail[-8:-4])[0]
        if n+8>len(s.tail): s.t0=size-n-8-20000; s.tail=get(s.u,s.t0,size-1)
        s.md=T(s.tail[-8-n:-8]).st(); s.rg=s.md[4]; s.src={}
        s.ix=[{b'.'.join(c[3][3]).decode().split('.')[0]:c for c in r[1]} for r in s.rg]
    def rng(s,a,b): return s.tail[a-s.t0:b-s.t0+1] if a>=s.t0 else get(s.u,a,b)
    def stats(s,k):
        st=s.ix[k]['source_id'][3].get(12,{}); f=lambda x: struct.unpack('<q',x)[0]; return f(st.get(6,st.get(2))),f(st.get(5,st.get(1)))
    def ids(s,k):
        if k not in s.src: s.src[k]=s.flat(k,'source_id')
        return s.src[k]
    def chunk(s,k,col):
        m=s.ix[k][col][3]; a=m.get(11) or m[9]; a=min(a,m[9]); return m,a
    def flat(s,k,col):
        # whole small flat column through pyarrow: build a sparse file view
        import pyarrow.parquet as pq
        m,a=s.chunk(k,col); d=get(s.u,a,a+m[7]-1); f=g.RF(s.u,s.n); f.c[(s.t0,s.n)]=s.tail; f.c[(a,a+m[7])]=d
        r=pq.ParquetFile(pa.PythonFile(f,'r')).read_row_group(k,columns=[col]).column(0).to_numpy(zero_copy_only=False); B[0]+=f.got; return r
    def listrow(s,k,col,row):
        c=s.ix[k][col]; m=c[3]; oi=T(s.rng(c[4],c[4]+c[5]-1)).st()[1]; ps=[(x[1],x[2],x.get(3,0)) for x in oi]; ps=[p for p in ps]
        i=max(j for j,p in enumerate(ps) if p[2]<=row); off,sz,fr=ps[i]; last=(ps[i+1][2] if i+1<len(ps) else s.rg[k][3]); frac=(row-fr+1)/(last-fr)
        need=int(min(sz,sz*frac*1.005+135000)); raw=get(s.u,off,off+need-1)
        while True:
            t=T(raw); h=t.st(); body=raw[t.p:]
            try: return s.dec(h,body,row-fr,m)
            except (EOFError,OSError,pa.ArrowInvalid) as e:
                if len(raw)>=sz: raise
                raw+=get(s.u,off+len(raw),off+min(sz,len(raw)+200000)-1)
    def dec(s,h,body,r,m):
        assert m[4]==6; st=pa.CompressedInputStream(pa.BufferReader(body),'zstd')
        def rd(n):
            b=b''
            while len(b)<n:
                x=st.read(n-len(b))
                if not x: raise EOFError
                b+=x
            return b
        dp=h[5]; nv=dp[1]; assert dp[2]==0,'encoding %r'%dp[2]
        rl=rd(struct.unpack('<I',rd(4))[0]); dl=rd(struct.unpack('<I',rd(4))[0])
        rep=levels(rl,nv,1); w=max(1,int(dl[1] if False else 0)) if False else None
        for w in (2,1,3):
            try: de=levels(dl,nv,w)
            except Exception: continue
            if de.max()<=3 and (de.max()>=1): break
        mx=de.max(); st0=np.flatnonzero(rep==0); a=st0[r]; b=st0[r+1] if r+1<len(st0) else nv; v0=int((de[:a]==mx).sum()); nn=int((de[a:b]==mx).sum())
        if nn==0: return None
        rd(8*v0) if v0<1 else [rd(min(8*v0-x,1<<20)) for x in range(0,8*v0,1<<20)]
        return np.frombuffer(rd(8*nn),'<f8').tolist()
def index():
    import gzip; p=os.path.dirname(os.path.abspath(__file__))+'/index.json.gz'
    if not os.path.exists(p): json.dump(g.files(TAB),gzip.open(p,'wt'))
    return json.load(gzip.open(p,'rt'))
def locate(sid,L,cache={}):
    n=g.name(sid); C=[f for f in L if n.startswith(f[0])]; lo,hi=0,len(C)-1
    r=C[0][0] if C else ''; e=2*(12-len(r)+1); base=0
    for ch in n[:len(r)]: base=base*4+'0123456789AB'.index(ch)
    a0,b0=base<<(e+35),(base+1)<<(e+35)
    while lo<=hi:
        mid=min(hi,max(lo,lo+int((sid-a0)/max(1,b0-a0)*(hi-lo+1)))); p=C[mid][1]
        if p not in cache:
            if len(cache)>12: cache.pop(next(iter(cache)))
            cache[p]=F(p,C[mid][2])
        f=cache[p]; mn=f.stats(0)[0]; mx=f.stats(len(f.rg)-1)[1]
        if sid<mn: hi,b0=mid-1,mn
        elif sid>mx: lo,a0=mid+1,mx
        else:
            for k in range(len(f.rg)):
                a,b=f.stats(k)
                if a<=sid<=b:
                    i=np.flatnonzero(f.ids(k)==sid)
                    if len(i): return f,k,int(i[0])
            return None
    return None
if __name__=='__main__':
    ids=sorted(int(x.split()[0]) for x in open(sys.argv[1]) if x.strip()); out=sys.argv[2]; bands=sys.argv[3]; mx=float(sys.argv[4]); t0=time.time()
    done={json.loads(l)['source_id'] for l in open(out)} if os.path.exists(out) else set(); L=index(); B[0]=0; o=open(out,'a'); miss=0; n=0
    for s in ids:
        if str(s) in done: continue
        if B[0]/1e6>mx: print('byte limit',flush=True); break
        if time.time()-t0>float(os.environ.get('TMAX','3000')): print('time limit',flush=True); break
        try:
            h=locate(s,L)
            if h is None: miss+=1; o.write(json.dumps(dict(source_id=str(s),missing=1))+'\n'); o.flush(); print('NOT IN FILES',s,flush=True); continue
            f,k,r=h; d=dict(source_id=str(s),loc=[f.u,f.n,k,r])
            for b in ('bp','rp'):
                if b in bands: d[b]=f.listrow(k,b+'_coefficients',r)
            o.write(json.dumps(d)+'\n'); o.flush(); n+=1
        except Exception as e: print('ERR',s,repr(e)[:160],flush=True)
        if n%20==1: print(n,'%.1f MB %.0f s'%(B[0]/1e6,time.time()-t0),flush=True)
    print('RESULT new',n,'missing',miss,'asked',len(ids),'%.1f MB %.0f s'%(B[0]/1e6,time.time()-t0),time.ctime(),flush=True)
