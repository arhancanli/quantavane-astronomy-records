"""scan.py TARURL CATDIR OUTPREFIX [maxstars]  - stream an OGLE phot tar.gz (I band), per star: wide 2nd-harmonic period search around the catalogue period and phase of the light minimum per season. Nothing is stored but small npz chunks."""
import sys,os,time,tarfile,urllib.request,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lc import fitz,clip
S=26; REL=4e-3; RELC=1.5e-2; NC=60; PMAX=5.0
class Net:
    def __init__(s,u): s.u=u; s.p=0; s.r=None; s.open()
    def open(s):
        for k in range(30):
            try: s.r=urllib.request.urlopen(urllib.request.Request(s.u,headers={'User-Agent':'python-client','Range':'bytes=%d-'%s.p}),timeout=120); return
            except Exception as e: print('reopen',s.p,e,flush=True); time.sleep(20)
        raise SystemExit('net')
    def read(s,n=-1):
        while True:
            try:
                d=s.r.read(n)
                if d or n==0: s.p+=len(d); return d
                cl=s.r.headers.get('Content-Range','/0').split('/')[-1]
                if int(cl)<=s.p: return d
            except Exception as e: print('read',e,flush=True)
            time.sleep(5); s.open()
def cat(d):
    c={}
    for f in ('ecl.dat','ell.dat'):
        for l in open(os.path.join(d,f)):
            try: p=float(l[34:48]); c[l[:19].strip()]=(p,float(l[49:62]))
            except ValueError: pass
    return c
def star(t,m,e,P0,edges):
    """t = HJD-2450000"""
    o=np.argsort(t); t,m,e=t[o],m[o],np.maximum(e[o],0.004); si=np.searchsorted(edges,t); r=np.empty_like(m); 
    for s in np.unique(si): k=si==s; r[k]=m[k]-np.median(m[k])
    q=np.abs(r)<6*(1.4826*np.median(np.abs(r))+0.01); t,m,e,r,si=t[q],m[q],e[q],r[q],si[q]
    if len(t)<40: return None
    T=max(t[-1]-t[0],200.); w=1/(e*e+1e-4); w/=w.sum(); tc=t.mean(); x=t-tc
    f,p,p0,p2=wide(x,w*r,2/P0,T,REL); c=0.0; out,q=phases(t,x,m,e,si,f,c); Q=p/(q/2) if q>0 else 9
    fs=out[:,6]; k=np.isfinite(fs)&(out[:,7]>0.35*out[:,3])     # season periods: trend = strong drift (as V1309 Sco), either sign
    if k.sum()>=4 and Q<1.6:
        ts=out[k,0]-tc; y=fs[k]*2-2/P0; j=np.argsort(ts); cs=[]
        sl=np.array([(y[u]-y[v])/(ts[u]-ts[v]) for u in range(len(y)) for v in range(u)]); c0=np.median(sl)
        sc=1.4826*np.median(np.abs(y-c0*ts-np.median(y-c0*ts)))+2e-6; sig=sc/np.sqrt(((ts-ts.mean())**2).sum())
        if abs(c0)>3*sig and abs(c0)>1/T**2:
            best=(p*1.1,f,0.0); m1=int(min(max(4*sig*T**2,4),40)); f00=np.median(y-c0*ts)+2/P0
            for j in range(-m1,m1+1):
                cj=c0+j*max(4*sig*T**2,4)/m1/T**2; g,pj,_,_=wide(x,w*r*np.exp(-1j*np.pi*cj*x*x),f00,T,3e-3)
                if pj>best[0]: best=(pj,g,cj)
            if best[2]!=0: p,f,c=best; out,q=phases(t,x,m,e,si,f,c)
    return f,tc,len(t),T,float(p),float(p0),float(p2),c,float(q),out
def wide(x,wr,f2,T,rel,O=4):
    n=int(np.ceil(rel*f2*O*T)); df=1/(O*T); a=(wr*np.exp(-2j*np.pi*((x*(f2-n*df))%1))).astype(np.complex64)
    pw=np.empty(2*n+1,np.float32); B=64; G=np.exp(-2j*np.pi*np.outer(np.arange(B),(x*df)%1)).astype(np.complex64); stB=np.exp(-2j*np.pi*((x*df*B)%1)).astype(np.complex64)
    for k in range(0,2*n+1,B): h=G@a; j=min(B,2*n+1-k); pw[k:k+j]=np.abs(h[:j]); a=a*stB
    i=int(pw.argmax()); lo=max(i-6,0); hi=i+7; p2=max(pw[:lo].max() if lo else 0,pw[hi:].max() if hi<len(pw) else 0); d=0
    if 0<i<2*n: y0,y1,y2=pw[i-1:i+2]; d=0.5*(y0-y2)/(y0-2*y1+y2+1e-12)
    return (f2+(i-n+d)*df)/2,float(pw[i]),float(pw[n]),float(p2)
def phases(t,x,m,e,si,f,c):
    """phase of light minimum per season, in cycles of P/2, against 2*f*x + c*x^2/2 ; x = t - tc"""
    tw=x+0.25*c/f*x*x; out=np.full((S,8),np.nan,np.float32); k0=0
    for s in np.unique(si):
        k=np.where(si==s)[0]
        if len(k)<12 or k0>=S: continue
        K=4 if len(k)>=40 else 2
        try: g=clip(tw[k],m[k],e[k],f,K); kk=k[g]; b,C,s2=fitz(tw[kk],m[kk],e[kk],f,K)
        except Exception: continue
        A2=b[3]**2+b[4]**2; va=(b[3]**2*C[4,4]+b[4]**2*C[3,3]-2*b[3]*b[4]*C[3,4])/A2**2
        out[k0]=(t[kk].mean(),np.arctan2(b[4],b[3])/(2*np.pi),np.sqrt(max(va,0))/(2*np.pi),A2**.5,len(kk),b[0],np.nan,0)
        Ts=t[kk].max()-t[kk].min()
        if Ts>60 and len(kk)>=25:
            xs=x[kk]-x[kk].mean(); ws=1/(e[kk]**2+1e-4); ws/=ws.sum(); ms=m[kk]-np.average(m[kk],weights=ws); g,pp,_,_=wide(xs,ws*ms,2*f+c*x[kk].mean(),Ts,RELC,3); out[k0,6:]=(g,2*pp)
        k0+=1
    q=float(np.nansum(out[:,3]*out[:,4])/max(np.nansum(out[:,4]),1)) if k0 else 0.0
    return out,q
def main(url,catdir,out,mx=10**9):
    C=cat(catdir); print('START',url,len(C),time.ctime(),flush=True)
    edges=np.array([1500+365.25*k-15 for k in range(0,30)]) # season cut in mid December: JD 2451500 = Nov 1999
    edges=np.array([1544.5-15+365.25*k for k in range(0,30)]); ids=[];H=[];Z=[]; n=0; seen=0; t0=time.time(); ch=0
    def flush():
        nonlocal ids,H,Z,ch
        if ids: np.savez_compressed('%s_%04d.npz'%(out,ch),id=np.array(ids),h=np.array(H),z=np.array(Z,np.float32)); ch+=1; ids,H,Z=[],[],[]
    with tarfile.open(fileobj=Net(url),mode='r|gz',bufsize=1<<20) as tf:
        for mem in tf:
            if not mem.isfile() or '/I/' not in mem.name: continue
            i=os.path.basename(mem.name)[:-4]; seen+=1
            if i not in C or C[i][0]>PMAX or C[i][0]<=0: continue
            try: a=np.array(tf.extractfile(mem).read().split(),float).reshape(-1,3)
            except ValueError: continue
            if len(a)<40: continue
            r=star(a[:,0]-2450000.,a[:,1],a[:,2],C[i][0],edges)
            if r is None: continue
            ids.append(i); H.append((C[i][0],C[i][1])+r[:-1]); Z.append(r[-1]); n+=1
            if n%20000==0: flush(); print(n,seen,i,'%.0f s'%(time.time()-t0),flush=True)
            if n>=mx: break
    flush(); print('RESULT',n,seen,time.ctime(),flush=True)
if __name__=='__main__': main(sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]) if len(sys.argv)>4 else 10**9)
