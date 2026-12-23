"""Read single stars from the Gaia DR4 bulk parquet with the parquet page index: one tail request a file, then only the pages that hold the star. No login."""
import http.client,struct,time,re,numpy as np,pyarrow as pa,ssl
try: import certifi; CTX=ssl.create_default_context(cafile=certifi.where())
except ImportError: CTX=ssl.create_default_context()
H='gaia-dr4.eu-1.cdn77-storage.com'; ROOT='/Gaia/gdr4/'
class Net:
    def __init__(s): s.c=None; s.n=s.b=0
    def get(s,path,rng=None,tail=None):
        h={'User-Agent':'python-client'}
        if rng: h['Range']='bytes=%d-%d'%rng
        if tail: h['Range']='bytes=-%d'%tail
        for k in range(6):
            try:
                if s.c is None: s.c=http.client.HTTPSConnection(H,timeout=60,context=CTX)
                s.c.request('GET',path,headers=h); r=s.c.getresponse(); d=r.read()
                if r.status in(200,206): s.n+=1; s.b+=len(d); return d
                err='HTTP %d'%r.status
                if r.status in(403,404): raise FileNotFoundError(path+' '+err)
            except FileNotFoundError: raise
            except Exception as e: err=repr(e)[:80]
            try: s.c.close()
            except Exception: pass
            s.c=None; time.sleep(2*(k+1))
        raise IOError(path[-60:]+' '+err)
def vi(b,p):
    r=q=0
    while True:
        x=b[p]; p+=1; r|=(x&127)<<q; q+=7
        if x<128: return r,p
def val(b,p,t):
    if t in(1,2): return t==1,p
    if t==3: return b[p],p+1
    if t in(4,5,6): v,p=vi(b,p); return (v>>1)^-(v&1),p
    if t==7: return struct.unpack_from('<d',b,p)[0],p+8
    if t==8: n,p=vi(b,p); return bytes(b[p:p+n]),p+n
    if t in(9,10):
        h=b[p]; p+=1; n=h>>4; e=h&15
        if n==15: n,p=vi(b,p)
        o=[]
        for _ in range(n):
            if e in(1,2): o.append(b[p]==1); p+=1
            else: v,p=val(b,p,e); o.append(v)
        return o,p
    if t==12:
        d={}; f=0
        while True:
            h=b[p]; p+=1
            if h==0: return d,p
            if h>>4: f+=h>>4
            else: z,p=vi(b,p); f=(z>>1)^-(z&1)
            d[f],p=val(b,p,h&15)
    raise ValueError('thrift type %d'%t)
def hybrid(b,p,end,bw,n):
    if bw==0: return np.zeros(n,'i8')
    o=[];m=0;by=(bw+7)//8
    while m<n and p<end:
        h,p=vi(b,p)
        if h&1: k=(h>>1)*8; nb=(h>>1)*bw; x=np.unpackbits(np.frombuffer(b,'u1',nb,p),bitorder='little').reshape(-1,bw); o.append(x@(1<<np.arange(bw,dtype='i8'))); p+=nb; m+=k
        else: k=h>>1; v=int.from_bytes(b[p:p+by],'little'); p+=by; o.append(np.full(k,v,'i8')); m+=k
    return np.concatenate(o)[:n]
def delta(b,p,n):
    bs,p=vi(b,p); mb,p=vi(b,p); tot,p=vi(b,p); v,p=vi(b,p); first=(v>>1)^-(v&1); o=[np.array([first],'i8')]; got=1; per=bs//mb
    while got<tot:
        v,p=vi(b,p); mn=(v>>1)^-(v&1); w=b[p:p+mb]; p+=mb
        for q in w:
            if got>=tot: break
            if q: x=np.unpackbits(np.frombuffer(b,'u1',per*q//8,p),bitorder='little').reshape(-1,q).astype('u8'); d=(x<<np.arange(q,dtype='u8')).sum(1).astype('i8'); p+=per*q//8
            else: d=np.zeros(per,'i8')
            o.append(d+mn); got+=per
    return np.cumsum(np.concatenate(o)[:tot])[:n]
DT={2:'<i8',4:'<f4',5:'<f8',1:'<i4'}
class File:
    TAIL=196608
    def __init__(s,net,path):
        s.net,s.path=net,path; d=net.get(path,tail=s.TAIL); n=struct.unpack('<I',d[-8:-4])[0]
        if n+8>len(d): d=net.get(path,tail=n+8+65536)
        s.d=d; s.m,_=val(d,len(d)-8-n,12); s.rg=[]; s.dic={}
        for r in s.m[4]:
            c={b'.'.join(x[3][3]).decode():x for x in r[1]}; st=c['source_id'][3][12]; s.rg.append((struct.unpack('<q',st.get(6,st.get(2)))[0],struct.unpack('<q',st.get(5,st.get(1)))[0],c,r[3]))
        s.lo=min(x[0] for x in s.rg); s.hi=max(x[1] for x in s.rg); s.oi={}
    def size(s): # file size from the last column's index position is not needed: tail offsets are found with a Range answer
        return s.total
    def piece(s,off,n):
        return s.net.get(s.path,rng=(off,off+n-1))
    def index(s,g,col,kind):
        k=(g,col,kind)
        if k not in s.oi: c=s.rg[g][2][col]; a,n=(c[4],c[5]) if kind=='o' else (c[6],c[7]); s.oi[k]=val(s.blob(a,n),0,12)[0]
        return s.oi[k]
    def blob(s,a,n):
        """all page indexes of the file lie together before the footer: fetch that block once"""
        if not hasattr(s,'ib'):
            lo=min(c[j] for r in s.rg for c in r[2].values() for j in(4,6)); hi=max(c[j]+c[j+1] for r in s.rg for c in r[2].values() for j in(4,6)); ft=struct.unpack('<I',s.d[-8:-4])[0]+8; have=len(s.d)-ft
            s.ib=(lo,s.d[have-(hi-lo):have]) if hi-lo<=have else (lo,s.piece(lo,hi-lo)); s.d=None
        lo,b=s.ib; return b[a-lo:a-lo+n]
    def page(s,g,col,i):
        c=s.rg[g][2][col]; loc=s.index(g,col,'o')[1][i]; b=s.piece(loc[1],loc[2]); h,p=val(b,0,12); typ=c[3][1]; dt=DT[typ]
        if 5 in h: raw=pa.decompress(b[p:p+h[3]],h[2],codec='zstd',asbytes=True) if h[2] else b''; n,enc=h[5][1],h[5][2]; ln=struct.unpack_from('<I',raw,0)[0]; dl=hybrid(raw,4,4+ln,1,n); q=4+ln
        else: v=h[8]; n,enc=v[1],v[4]; x=b[p:p+h[3]]; ln=v[5]+v[6]; dl=hybrid(x,v[6],ln,1,n) if v[5] else np.ones(n,'i8'); raw=x[ln:]; raw=pa.decompress(raw,h[2]-ln,codec='zstd',asbytes=True) if v.get(7,True) and len(raw) else raw; q=0
        nn=int(dl.sum())
        if enc==0: v=np.frombuffer(raw,dt,nn,q)
        elif enc in(2,8): v=s.dict(g,col)[hybrid(raw,q+1,len(raw),raw[q],nn)]
        elif enc==5: v=delta(raw,q,nn)
        elif enc==9: w=np.dtype(dt).itemsize; v=np.frombuffer(raw,'u1',nn*w,q).reshape(w,nn).T.copy().view(dt).ravel()
        else: raise ValueError('encoding %d'%enc)
        if nn==n: return v
        o=np.full(n,np.nan) if dt!='<i8' else np.zeros(n,'i8'); o[dl==1]=v; return o
    def dict(s,g,col):
        if (g,col) not in s.dic: c=s.rg[g][2][col][3]; a=c[11]; n=s.index(g,col,'o')[1][0][1]-a; b=s.piece(a,n); h,p=val(b,0,12); s.dic[(g,col)]=np.frombuffer(pa.decompress(b[p:p+h[3]],h[2],codec='zstd',asbytes=True),DT[c[1]],h[7][1])
        return s.dic[(g,col)]
    def find(s,sid):
        """(row group, first row, last row+1) pieces that hold the star"""
        o=[]
        for g,(lo,hi,c,nr) in enumerate(s.rg):
            if not lo<=sid<=hi: continue
            ci=s.index(g,'source_id','c'); L=s.index(g,'source_id','o')[1]; un=lambda x:struct.unpack('<q',x)[0]
            for i in range(len(L)):
                if not ci[1][i] and un(ci[2][i])<=sid<=un(ci[3][i]):
                    v=s.page(g,'source_id',i); k=np.where(v==sid)[0]
                    if len(k): o.append((g,L[i][3]+k[0],L[i][3]+k[-1]+1))
        return o
    def rows(s,where,cols):
        out={c:[] for c in cols}
        for g,a,b in where:
            for c in cols:
                L=s.index(g,c,'o')[1]; st=[x[3] for x in L]+[s.rg[g][3]]
                for i in range(len(L)):
                    if st[i]<b and st[i+1]>a: v=s.page(g,c,i); out[c].append(v[max(a-st[i],0):b-st[i]])
        return {c:np.concatenate(v) if v else np.array([]) for c,v in out.items()}
def hname(sid): h=int(sid)>>35; return '0123456789AB'[h>>24]+''.join(str((h>>(2*i))&3) for i in range(11,-1,-1))
class Table:
    def __init__(s,net,tab='Photometry/EpochPhotometry',listing=None):
        s.net,s.tab=net,tab; t=listing or net.get(ROOT+tab+'/_data_file_sizes.txt').decode(); s.R={}
        for l in t.splitlines():
            m=re.search(r'region=([^/]+)/',l)
            if m: s.R.setdefault(m[1],[]).append(ROOT+tab+'/'+l.split()[0][2:])
        for v in s.R.values(): v.sort()
        s.F={}
    def region(s,sid): n=hname(sid); return next((n[:k] for k in range(len(n),0,-1) if n[:k] in s.R),None)
    def file(s,p):
        if p not in s.F:
            if len(s.F)>40: s.F.pop(next(iter(s.F)))
            s.F[p]=File(s.net,p)
        return s.F[p]
    def locate(s,sid):
        """files of a region are in star order: binary search on the ranges, plus the neighbour if the star straddles two files"""
        r=s.region(sid)
        if r is None: return []
        L=s.R[r]; a,b=0,len(L)-1
        while a<b:
            m=(a+b)//2
            if s.file(L[m]).hi<sid: a=m+1
            else: b=m
        o=[(L[a],w) for w in [s.file(L[a]).find(sid)] if w]
        if o and s.file(L[a]).hi==sid and a+1<len(L): w=s.file(L[a+1]).find(sid); o+=[(L[a+1],w)] if w else []
        return o
    def read(s,loc,cols):
        x=[s.file(p).rows(w,cols) for p,w in loc]; return {c:np.concatenate([y[c] for y in x]) for c in cols}
GC=['g_obs_time','g_flux','g_flux_error']; XC=[b+c for b in('bp','rp') for c in('_obs_time','_flux','_flux_error')]
