"""neardots: read single pages of a remote parquet file (own small thrift-compact reader), to keep downloads small."""
import sys,struct
sys.path.insert(0,'.')
class T:
    def __init__(s,b,p=0): s.b,s.p=b,p
    def vi(s):
        r=k=0
        while True:
            c=s.b[s.p]; s.p+=1; r|=(c&127)<<k; k+=7
            if c<128: return r
    def zz(s): v=s.vi(); return (v>>1)^-(v&1)
    def val(s,t):
        if t==1: return True
        if t==2: return False
        if t==3: s.p+=1; return s.b[s.p-1]
        if t in (4,5,6): return s.zz()
        if t==7: s.p+=8; return struct.unpack('<d',s.b[s.p-8:s.p])[0]
        if t==8: n=s.vi(); s.p+=n; return s.b[s.p-n:s.p]
        if t in (9,10):
            h=s.b[s.p]; s.p+=1; n=h>>4; e=h&15
            if n==15: n=s.vi()
            if e in (1,2):
                s.p+=n; return [x==1 for x in s.b[s.p-n:s.p]]
            return [s.val(e) for _ in range(n)]
        if t==12: return s.st()
        raise ValueError(t)
    def st(s):
        d={}; f=0
        while True:
            h=s.b[s.p]; s.p+=1
            if h==0: return d
            f=f+(h>>4) if h>>4 else s.zz()
            d[f]=s.val(h&15)
