import numpy as np,json,os
def binned(t,m,e,w=10.):
    if len(t)<6: return None
    o=np.argsort(t); t,m,e=t[o],m[o],e[o]; med=np.array([np.median(m[max(0,i-4):i+5]) for i in range(len(m))]); r=m-med; s=1.4826*np.median(abs(r-np.median(r)))+.005; g=abs(r)<5*np.hypot(s,e); t,m,e=t[g],m[g],e[g]
    b=np.floor(t/w).astype(int); u=np.unique(b); T=[];M=[];S=[]
    for x in u:
        q=b==x; W=1/(e[q]**2+.01**2); T.append((t[q]*W).sum()/W.sum()); M.append((m[q]*W).sum()/W.sum()); S.append(W.sum()**-.5)
    return np.array(T),np.array(M),np.array(S)
def load(gid,oids,use='GZ'):
    """gid Gaia number or None; oids [g oid, r oid]. returns t,y,e,k(zero point id),grp(0 Gaia,1 ZTF) or None"""
    L=[]
    p=f'data/lc/{gid}.json'
    if 'G' in use and gid and os.path.exists(p):
        g=json.load(open(p))['G']; t,f,e=(np.array(x,float) for x in g); q=(f>0)&(e/np.where(f>0,f,1)<.1); b=binned(t[q]+55197.,-2.5*np.log10(f[q]),1.0857*e[q]/f[q])
        if b: L.append((b,0,0))
    if 'Z' in use:
        for j,o in enumerate(oids):
            q=f'data/ztf/{o}.csv'
            if o and os.path.exists(q):
                a=[l.split(',')[:3] for l in open(q).read().split('\n')[1:] if l.count(',')>=3]
                if len(a)>5:
                    a=np.array(a,float); b=binned(a[:,0],a[:,1],a[:,2])
                    if b: L.append((b,j+1,1))
    if not L: return None
    t=np.concatenate([b[0] for b,_,_ in L]); y=np.concatenate([b[1]-np.median(b[1]) for b,_,_ in L]); e=np.concatenate([b[2] for b,_,_ in L]); k=np.concatenate([np.full(len(b[0]),i) for b,i,_ in L]); g=np.concatenate([np.full(len(b[0]),i) for b,_,i in L])
    if len(np.unique(g))==1: g=np.zeros_like(g)
    s=(t>56860); o=np.argsort(t[s]); return t[s][o],y[s][o],e[s][o],k[s][o],g[s][o]
