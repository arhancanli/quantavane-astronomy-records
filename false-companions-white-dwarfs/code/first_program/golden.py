"""Epoch astrometry of single stars from ESA's official bulk copy (Golden_sample/EpochAstrometry..., G < 16) by reading only the parquet pages that hold the star.
Own small reader of the parquet format (thrift compact headers, offset index, zstd, plain / dictionary / delta / byte-stream-split values)."""
import sys,os,re,struct,time,json,numpy as np,pyarrow as pa
sys.path.insert(0,'.'); import gaia_epoch as g
ROOT='../data/'; GOT=[0,0]
import http.client,urllib.parse
CON={}
def get(u,a,n):
    """range request over one kept-open connection (one request at a time)"""
    q=urllib.parse.urlsplit(u)
    for k in range(6):
        try:
            c=CON.get(q.netloc) or http.client.HTTPSConnection(q.netloc,timeout=60); CON[q.netloc]=c
            c.request('GET',urllib.parse.quote(q.path,safe='/=')if '%' not in q.path else q.path,headers={'User-Agent':'python-client','Range':'bytes=%d-%d'%(a,a+n-1)}); r=c.getresponse(); d=r.read()
            if r.status!=206: raise IOError('HTTP %d'%r.status)
            GOT[0]+=len(d); GOT[1]+=1; return d
        except Exception as e: CON.pop(q.netloc,None); err=e; time.sleep(3*(k+1))
    raise err
COL=['transit_id','obs_time_bary_corr','scan_pos_angle','parallax_factor_al','centroid_pos_al','centroid_pos_error_al','used_by_agis_al']
class T:                                                        # thrift compact protocol -> dict by field number
    def __init__(s,b,p=0): s.b,s.p=b,p
    def vi(s):
        r=k=0
        while 1:
            c=s.b[s.p]; s.p+=1; r|=(c&127)<<k; k+=7
            if c<128: return r
    def zz(s): x=s.vi(); return (x>>1)^-(x&1)
    def val(s,t):
        if t==1: return True
        if t==2: return False
        if t==3: s.p+=1; return s.b[s.p-1]
        if t in(4,5,6): return s.zz()
        if t==7: s.p+=8; return struct.unpack('<d',s.b[s.p-8:s.p])[0]
        if t==8: n=s.vi(); s.p+=n; return bytes(s.b[s.p-n:s.p])
        if t in(9,10):
            h=s.b[s.p]; s.p+=1; n=h>>4
            if n==15: n=s.vi()
            e=h&15
            if e in(1,2): r=[s.b[s.p+i]==1 for i in range(n)]; s.p+=n; return r
            return [s.val(e) for _ in range(n)]
        if t==12: return s.st()
        raise ValueError(t)
    def st(s):
        d={}; f=0
        while 1:
            h=s.b[s.p]; s.p+=1
            if h==0: return d
            f=f+(h>>4) if h>>4 else s.zz(); d[f]=s.val(h&15)
FOOT={}
def foot(u,size):
    if u not in FOOT:
        e=get(u,size-65536,65536); n=struct.unpack('<I',e[-8:-4])[0]
        if n+8>len(e): e=get(u,size-n-8,n+8)
        m=T(e[-8-n:-8]).st(); lev={}; sch=m[2]; pos=[1]
        def walk(path,d,r):
            x=sch[pos[0]]; pos[0]+=1; rp=x.get(3,0); d+=rp in(1,2); r+=rp==2; nm=path+[x[4].decode()]
            if x.get(5): [walk(nm,d,r) for _ in range(x[5])]
            else: lev[nm[0]]=(d,r)
        [walk([],0,0) for _ in range(sch[0][5])]; FOOT.clear(); FOOT[u]=(m,lev)
    return FOOT[u]
def rle(b,p,end,w,n):
    out=np.empty(n,np.int64); k=0; by=(w+7)//8; t=T(b,p)
    while k<n and t.p<end:
        h=t.vi()
        if h&1:
            c=(h>>1)*8; raw=np.frombuffer(b,np.uint8,(h>>1)*w,t.p); t.p+=(h>>1)*w; v=(np.unpackbits(raw,bitorder='little').reshape(-1,w)@(1<<np.arange(w,dtype=np.int64))) if w else np.zeros(c,int); m=min(c,n-k); out[k:k+m]=v[:m]; k+=m
        else:
            c=h>>1; v=int.from_bytes(b[t.p:t.p+by],'little'); t.p+=by; m=min(c,n-k); out[k:k+m]=v; k+=m
    return out
DT={1:'<i4',2:'<i8',4:'<f4',5:'<f8'}
def delta(b,n):
    t=T(b); bs=t.vi(); mb=t.vi(); tot=t.vi(); v=t.zz(); per=bs//mb; out=[v]
    while len(out)<tot:
        md=t.zz(); ws=b[t.p:t.p+mb]; t.p+=mb
        for w in ws:
            if len(out)>=tot: break
            raw=np.frombuffer(b,np.uint8,per*w//8,t.p); t.p+=per*w//8; x=np.unpackbits(raw,bitorder='little').reshape(per,w).astype(object)@np.array([1<<i for i in range(w)],object) if w else [0]*per
            for q in x: v+=md+int(q); out.append(v)
    return np.array(out[:n],dtype=np.int64)
def values(b,enc,typ,n,dic):
    if enc in(2,8): return dic[rle(b,1,len(b),b[0],n)]
    if typ==0: return (np.unpackbits(np.frombuffer(b,np.uint8),bitorder='little')[:n].astype(bool)) if enc==0 else rle(b,4,len(b),1,n).astype(bool)
    if enc==0: return np.frombuffer(b,DT[typ],n)
    if enc==9: w=np.dtype(DT[typ]).itemsize; return np.frombuffer(np.frombuffer(b,np.uint8,n*w).reshape(w,n).T.tobytes(),DT[typ])
    if enc==5: return delta(b,n)
    raise ValueError('encoding %d'%enc)
def page(b,typ,lev,dic):
    t=T(b); h=t.st(); raw=b[t.p:t.p+h[3]]; dec=lambda x,n: pa.Codec('zstd').decompress(bytes(x),n).to_pybytes()
    if h[1]==2: d=dec(raw,h[2]); return 'dict',np.frombuffer(d,DT[typ],h[7][1])
    D,R=lev; bits=lambda x:int(x).bit_length()
    if h[1]==0:
        d=dec(raw,h[2]); q=h[5]; n=q[1]; p=0; rl=np.zeros(n,int); dl=np.full(n,D)
        if R: m=struct.unpack('<I',d[p:p+4])[0]; rl=rle(d,p+4,p+4+m,bits(R),n); p+=4+m
        if D: m=struct.unpack('<I',d[p:p+4])[0]; dl=rle(d,p+4,p+4+m,bits(D),n); p+=4+m
        return 'data',rl,dl,values(d[p:],q[2],typ,int((dl==D).sum()),dic) if (dl==D).any() else np.zeros(0)
    q=h[8]; n=q[1]; a,c=q[6],q[5]; rl=rle(raw,0,a,bits(R),n) if R else np.zeros(n,int); dl=rle(raw,a,a+c,bits(D),n) if D else np.full(n,D); d=raw[a+c:]; d=dec(d,h[2]-a-c) if q.get(7,True) else bytes(d)
    return 'data',rl,dl,values(d,q[4],typ,int((dl==D).sum()),dic) if (dl==D).any() else np.zeros(0)
def span(u,cc,lo,hi,nrow):
    pl=T(get(u,cc[4],cc[5])).st()[1]; first=[x[3] for x in pl]+[nrow]; return first[np.searchsorted(first[:-1],lo,'right')-1],first[np.searchsorted(first[:-1],hi,'left')]
def star2(tab,sid,nc=2,cols=COL):
    """the star and up to nc control stars that lie completely inside the pages fetched for it"""
    n=g.name(sid)
    for reg,p,size in g.files(tab):
        if not n.startswith(reg): continue
        u=g.B+tab+'/'+p; m,lev=foot(u,size)
        for rg in m[4]:
            C={c[3][3][0].decode():c for c in rg[1]}; s=C['source_id'][3].get(12,{}); lo,hi=[struct.unpack('<q',s[k])[0] for k in(6,5)] if 5 in s else (0,2**63)
            if not lo<=sid<=hi: continue
            N=rg[3]; ids=np.array(column(u,C['source_id'],lev['source_id'],0,N)); w=np.flatnonzero(ids==sid)
            if len(w)==0: continue
            a,b=w[0],w[-1]+1; assert b-a==len(w); sp=[span(u,C[k],a,b,N) for k in cols]; L,R=max(x[0] for x in sp),min(x[1] for x in sp); assert L<=a and b<=R
            z={k:column(u,C[k],lev[k],L,R) for k in cols}; gm=np.array(column(u,C['g_mag'],lev['g_mag'],L,R)); nu=np.array(column(u,C['nu_eff_used_in_astrometry'],lev['nu_eff_used_in_astrometry'],L,R)); I=ids[L:R]
            cut=lambda x,y:dict({k:z[k][x-L:y-L] for k in cols},g_mag=[float(gm[x-L])],nu_eff=[float(nu[x-L])]); out={sid:cut(a,b)}
            U,f,cn=np.unique(I,return_index=True,return_counts=True); ok=(U!=sid)&(f>0)&(f+cn<len(I))&(cn>=40)&(abs(gm[f]-gm[a-L])<.6)&np.isfinite(nu[f]); d=np.where(ok,abs(nu[f]-(nu[a-L] if np.isfinite(nu[a-L]) else 1.6)),9); 
            for j in np.argsort(d)[:nc]:
                if d[j]<9: out[int(U[j])]=cut(L+f[j],L+f[j]+cn[j])
            return out
    return None
def column(u,cc,lev,lo,hi):
    """rows lo..hi-1 of one column chunk as a list (scalars or arrays)"""
    m=cc[3]; typ=m[1]; pl=T(get(u,cc[4],cc[5])).st()[1]; first=[x[3] for x in pl]; k0=np.searchsorted(first,lo,'right')-1; k1=np.searchsorted(first,hi,'left')
    a=pl[k0][1]; b=pl[k1-1][1]+pl[k1-1][2]; buf=get(u,a,b-a); dic=None; out=[]
    for k in range(k0,k1):
        x=buf[pl[k][1]-a:pl[k][1]-a+pl[k][2]]; h=T(x).st(); enc=h[5][2] if 5 in h else h[8][4]
        if enc in(2,8) and dic is None: s=m.get(11) or m[9]; dic=page(get(u,s,pl[0][1]-s),typ,None,None)[1]
        _,rl,dl,v=page(x,typ,lev,dic); D=lev[0]; row=np.cumsum(rl==0)-1; full=np.full(len(dl),np.nan) if typ in(4,5) else np.zeros(len(dl),v.dtype if len(v) else np.int64); full[dl==D]=v
        st=np.flatnonzero(rl==0); en=np.append(st[1:],len(rl))
        for i in range(max(lo,first[k])-first[k],min(hi-first[k],len(st))): out.append(full[st[i]] if lev[1]==0 else full[st[i]:en[i]])
    return out
def star(tab,sid,cols=COL):
    n=g.name(sid); res=None
    for reg,p,size in g.files(tab):
        if not n.startswith(reg): continue
        u=g.B+tab+'/'+p; m,lev=foot(u,size)
        for rg in m[4]:
            C={c[3][3][0].decode():c for c in rg[1]}; s=C['source_id'][3].get(12,{}); lo,hi=[struct.unpack('<q',s[k])[0] for k in(6,5)] if 5 in s else (0,2**63)
            if not lo<=sid<=hi: continue
            c=C['source_id']; pl=T(get(u,c[4],c[5])).st()[1]; ids=np.array(column(u,c,lev['source_id'],0,rg[3])); w=np.flatnonzero(ids==sid)
            if len(w)==0: continue
            a,b=w[0],w[-1]+1; assert b-a==len(w); r={k:column(u,C[k],lev[k],a,b) for k in cols}; res=r if res is None else {k:res[k]+r[k] for k in cols}
    return res
def tab(): return [p for p in re.findall(r'<Prefix>([^<]+)',g.get(g.B.replace('Gaia/gdr4/','')+'?list-type=2&prefix=Gaia/gdr4/Golden_sample/&delimiter=/').decode()) if 'pochAstrom' in p][0].replace('Gaia/gdr4/','').rstrip('/')
def save(sid,r,sub='ea/'): os.makedirs(ROOT+sub,exist_ok=True); np.savez_compressed(ROOT+sub+'%d.npz'%sid,**{k:np.array(v,object) if k in('scan_pos_angle','centroid_pos_al','centroid_pos_error_al','used_by_agis_al','obs_time_tcb') else np.array(v) for k,v in r.items()})
if __name__=='__main__':
    ids=[int(x) for x in open(sys.argv[1]).read().split()]; os.makedirs(ROOT+'ea',exist_ok=True); miss=ROOT+'ea_missing.txt'; M=set(open(miss).read().split()) if os.path.exists(miss) else set()
    todo=[i for i in ids if not os.path.exists(ROOT+'ea/%d.npz'%i) and str(i) not in M]; tb=tab(); t0=time.time(); cap=float(sys.argv[2]) if len(sys.argv)>2 else 300; print('START',time.strftime('%H:%M:%S'),tb,len(ids),'todo',len(todo),flush=True); bad=0
    for k,i in enumerate(todo):
        try: r=star2(tb,i); bad=0
        except Exception as e:
            print('FAIL',i,repr(e)[:200],flush=True); bad+=1
            if bad>5: break
            time.sleep(10); continue
        if r is None: open(miss,'a').write('%d\n'%i)
        else:
            for j,x in r.items():
                if j!=i: save(j,x,'ctl/')
            save(i,r[i]); r=r[i]
        if k<4 or k%20==0: print(time.strftime('%H:%M:%S'),k+1,'of',len(todo),i,'transits',len(r['transit_id']) if r else None,'%.1f MB %d requests'%(GOT[0]/1e6,GOT[1]),flush=True)
        if GOT[0]/1e6>cap: print('cap reached',flush=True); break
    print('RESULT',time.strftime('%H:%M:%S'),sum(os.path.exists(ROOT+'ea/%d.npz'%i) for i in ids),'of',len(ids),'%.0f MB'%(GOT[0]/1e6),flush=True)
