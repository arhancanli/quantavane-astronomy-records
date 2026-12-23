"""Mid-times of transits from light curves: every transit alone, depth free, quadratic baseline; then one mean time per TESS sector.

python3 time_transits.py get  "KELT-1 b" FOLDER     fetch the 2-minute light curves from the public TESS bucket of the archive (MAST)
python3 time_transits.py time "KELT-1 b" FOLDER     time them and compare with ../data/transit_times.csv
python3 time_transits.py time "WASP-103 b" FILE     the CHEOPS light curves (VizieR J/A+A/657/A52, table lccorr, tab separated)
Needs numpy, scipy and astropy.  Start values: ../data/start_values.csv
"""
import csv, glob, os, re, sys, urllib.request
import numpy as np
from functools import lru_cache
from scipy.optimize import least_squares
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', '')
ZG=np.linspace(0,1.45,1451)
from functools import lru_cache
@lru_cache(64)
def table(p,u1,u2,n=400):
    """light lost, as a function of centre distance, by summing rings of the star that the planet covers"""
    e=np.linspace(0,1,n+1); r=(e[1:]+e[:-1])/2; dr=1/n; mu=np.sqrt(1-r*r); I=1-u1*(1-mu)-u2*(1-mu)**2
    z=ZG[:,None]; c=(r*r+z*z-p*p)/np.maximum(2*r*z,1e-12); k=np.arccos(np.clip(c,-1,1))
    return (I*2*r*k*dr).sum(1)/(I*2*np.pi*r*dr).sum()
def loss(dt,P,s):
    """dt in days from mid-transit; s=(aR,b,p,u1)"""
    aR,b,p,u1=s; w=2*np.pi*dt/P; z=np.sqrt((aR*np.sin(w))**2+(b*np.cos(w))**2)
    return np.where(np.cos(w)>0,np.interp(z,ZG,table(p,u1,.2),right=0.),0.)
def smear(dt,P,s,ex):
    return sum(loss(dt+o*ex,P,s) for o in (-1/3,0,1/3))/3
def dur(P,s): 
    aR,b,p,_=s; return P/np.pi*np.arcsin(np.sqrt(max((1+p)**2-b*b,.01))/aR)
def windows(t,P,T0,half):
    E=np.round((t-T0)/P).astype(int)
    for e in np.unique(E):
        k=np.flatnonzero((E==e)&(abs(t-T0-e*P)<half))
        if len(k)>20: yield e,k
def one(t,y,tc,P,s,ex,span=.03,step=20/86400.,need=.75):
    """mid-time of one transit: chi2 on a grid of mid-times, all other terms linear"""
    D=dur(P,s); x=(t-tc)/D; dt=np.median(np.diff(t))
    if len(t)<need*(t.max()-t.min())/dt or t.min()>tc-.9*D or t.max()<tc+.9*D: return None
    for a in (-.5,.5):
        if (abs(x-a)<.2).sum()*dt/D<.6*.4: return None
    B=np.c_[np.ones_like(x),x,x*x]; keep=np.ones(len(t),bool); c0=0.
    FX=np.arange(-1.7*D-span*2,1.7*D+span*2,10/86400.); FM=smear(FX,P,s,ex)
    for it in range(3):
        G=np.arange(c0-span/(1+9*(it>0)),c0+span/(1+9*(it>0))+step/2,step/(1+3*(it>0))); X2=[]
        Q,_=np.linalg.qr(B[keep]); r0=y[keep]-Q@(Q.T@y[keep])
        for g in G:
            m=np.interp(t[keep]-tc-g,FX,FM); m=m-Q@(Q.T@m); mm=m@m; X2.append(r0@r0-(m@r0)**2/mm if m@r0<0 else r0@r0)
        X2=np.array(X2); i=int(np.argmin(X2))
        if i in (0,len(G)-1): return None
        c0=G[i]
        A=np.c_[B,-smear(t-tc-c0,P,s,ex)]; co=np.linalg.lstsq(A[keep],y[keep],rcond=None)[0]; r=y-A@co; sg=1.4826*np.median(abs(r[keep]-np.median(r[keep]))); keep=abs(r)<4*sg
    j=slice(max(i-6,0),i+7); q=np.polyfit(G[j]-c0,X2[j],2)
    if q[0]<=0: return None
    s2=r[keep].var()*len(r[keep])/(len(r[keep])-5); e=np.sqrt(s2/q[0]); c=c0-q[1]/2/q[0]
    nb=max(int(round(12/1440/dt)),2); u=r[keep]; u=u[:len(u)//nb*nb].reshape(-1,nb).mean(1); beta=max(1,u.std()*np.sqrt(nb)/np.sqrt(s2))
    return tc+c,e*beta,co[3],np.sqrt(s2)
def shape(L,P,T0s,s0,ex=120/86400.,maxtr=60):
    """shape from the planet's own transits, each one flattened with its own baseline"""
    D=dur(P,s0); X=[];Y=[]
    for s,(t,y) in L.items():
        for e,k in list(windows(t,P,T0s[s],1.6*D))[:maxtr]:
            x=t[k]-T0s[s]-e*P; o=abs(x)>.62*D
            if (o&(x<0)).sum()<8 or (o&(x>0)).sum()<8: continue
            c=np.polyfit(x[o]/D,y[k][o],2); X.append(x); Y.append(y[k]/np.polyval(c,x/D))
    X=np.concatenate(X);Y=np.concatenate(Y); e=np.linspace(-1.6*D,1.6*D,161); i=np.digitize(X,e)-1
    b=np.array([[X[i==j].mean(),np.median(Y[i==j]),1.25*Y[i==j].std()/np.sqrt((i==j).sum())] for j in range(160) if (i==j).sum()>5])
    f=lambda v:(1-v[4]*smear(b[:,0]-v[5],P,(v[0],v[1],s0[2],v[2]),ex)+v[3]+v[6]*(b[:,0]/D)**2-b[:,1])/b[:,2]
    best=None
    for b0 in (.2,.5,.8):
        r=least_squares(f,[s0[0],b0,.3,0,1,0,0],bounds=([s0[0]*.6,0,0,-.01,.1,-.02,-.02],[s0[0]*1.6,1.05,.8,.01,3,.02,.02]),x_scale=[1,.3,.3,1e-4,.2,1e-3,1e-3])
        if best is None or r.cost<best.cost: best=r
    v=best.x; return (v[0],v[1],s0[2],v[2]),v[4],2*best.cost/(len(b)-7),b
def rough(t,y,P,T0,s):
    """first guess for the sector: fold, slide the model over +-0.06 d"""
    D=dur(P,s); G=np.arange(-.06,.0601,.002); X=[]
    f=np.empty_like(y); 
    for g in G:
        x=(t-T0-g+P/2)%P-P/2; i=abs(x)<.45*D; o=(abs(x)>.6*D)&(abs(x)<1.3*D); X.append(np.median(y[o])-np.median(y[i]))
    return T0+G[int(np.argmax(X))]
def sector_times(L,P,T0,s,ex=120/86400.):
    out=[];allt=[]
    for sec,(t,y) in L.items():
        T1=rough(t,y,P,T0,s); D=dur(P,s); R=[]
        for e,k in windows(t,P,T1,min(1.25*D,.45*P)):
            r=one(t[k],y[k],T1+e*P,P,s,ex)
            if r and r[2]>0 and r[1]<600/86400.: R.append((e,)+r)
        if len(R)<3: continue
        R=np.array(R); m=np.median(R[:,3]); R=R[(R[:,3]>.6*m)&(R[:,3]<1.5*m)]; R=R[R[:,2]<4*np.median(R[:,2])]
        d=R[:,1]-T1-R[:,0]*P; e=R[:,2].copy(); g=np.ones(len(d),bool)
        for _ in range(4): c=np.average(d[g],weights=e[g]**-2); q=max(1,np.sqrt(((d[g]-c)**2/e[g]**2).sum()/max(g.sum()-1,1))); g=abs(d-c)<4*q*e
        if g.sum()<3: continue
        E0=int(round(np.average(R[g,0],weights=e[g]**-2))); n0=int(round((T1-T0)/P)); se=q*np.sqrt(1/(e[g]**-2).sum())
        out.append(dict(sector=sec,E=E0+n0,t=T1+E0*P+c,e=se*86400,n=int(g.sum()),q=float(q))); allt+=[dict(sector=sec,E=int(a)+n0,t=b,e=c_*86400,dep=d_) for a,b,c_,d_,_ in R[g]]
    return out,allt

def read_tess(folder, col='SAP_FLUX'):
    from astropy.io import fits
    out={}
    for f in sorted(glob.glob(os.path.join(folder,'*_lc.fits'))+glob.glob(os.path.join(folder,'*_s[0-9]*.fits'))):
        if 'fast' in f: continue
        with fits.open(f,memmap=False) as h: s=int(h[0].header['SECTOR']); d=h[1].data; t=np.array(d['TIME'],float); y=np.array(d[col],float); q=np.array(d['QUALITY'])
        g=np.isfinite(t+y)&(q==0); t,y=t[g],y[g]; out[s]=(t+2457000.,y/np.median(y))
    return dict(sorted(out.items()))
def get(tic, folder, last=110):
    B='https://stpubdata.s3.amazonaws.com/'; t='%016d'%int(tic); os.makedirs(folder,exist_ok=True); ask=lambda u: urllib.request.urlopen(u,timeout=60).read()
    for s in range(1,last):
        for y in re.findall(r'<Key>([^<]*_lc.fits)</Key>',ask(B+'?list-type=2&prefix=tess/public/tid/s%04d/%s/%s/%s/%s/'%(s,t[:4],t[4:8],t[8:12],t[12:])).decode()):
            if 'fast' not in y: open(os.path.join(folder,y.split('/')[-1]),'wb').write(ask(B+y)); print(y.split('/')[-1],flush=True)
def time_tess(L, v):
    P,T0,aR=float(v['period_d']),float(v['t0_bjd']),float(v['a_over_rstar']); inc=float(v['inclination_deg'] or 80.); p=np.sqrt(float(v['depth'])); s=(aR,min(abs(aR*np.cos(np.radians(inc))),.85),float(np.clip(p,.03,.2)),.3); nx=lambda q,a:(q[0],q[1],float(np.clip(q[2]*np.sqrt(a),.02,.25)),q[3])
    for _ in range(2): q,a,c2,b=shape(L,P,{k:rough(t,y,P,T0,s) for k,(t,y) in L.items()},s); s=nx(q,a)
    for _ in range(2):      # phases of the sectors refined with the first times
        S,A=sector_times(L,P,T0,s); T0s={x['sector']:x['t']-x['E']*P for x in S}; q,a,c2,b=shape({k:L[k] for k in T0s},P,T0s,s); s=nx(q,a)
    return s,*sector_times(L,P,T0,s)
def time_cheops(f, v):
    P,T0=float(v['period_d']),float(v['t0_bjd']); R=[l.rstrip('\n').split('\t') for l in open(f) if l.strip() and l[0]!='#']; h=[x.strip() for x in R[0]]; i,j=[k for k,x in enumerate(h) if 'BJD' in x][0],h.index('Flux'); a=np.array([[float(r[i]),float(r[j])] for r in R[3:]]); t=a[:,0]+(2400000. if a[0,0]<1e5 else 0); o=np.argsort(t); t,y=t[o],a[o,1]; c=np.flatnonzero(np.diff(t)>.2)+1
    L={i+1:(tt,yy/np.median(yy)) for i,(tt,yy) in enumerate(zip(np.split(t,c),np.split(y,c)))}; s=(2.97,.15,.115,.4); q,m,c2,b=shape(L,P,{k:T0 for k in L},s,ex=0.); s=(q[0],q[1],q[2]*np.sqrt(m),q[3]); S=[]
    for i,(t,y) in L.items():
        E=round((t.mean()-T0)/P); k=abs(t-T0-E*P)<1.375*dur(P,s); r=one(t[k],y[k],T0+E*P,P,s,0.,span=.02,need=.4) if k.sum()>30 else None
        if r: S.append(dict(sector=i,E=int(E),t=r[0],e=r[1]*86400,n=1))
    return s,S,S
if __name__=='__main__':
    what,obj,place=sys.argv[1:4]; v=[r for r in csv.DictReader(open(D+'start_values.csv')) if r['object']==obj][0]
    if what=='get': get(v['tic'],place); sys.exit()
    s,S,A=time_cheops(place,v) if os.path.isfile(place) else time_tess(read_tess(place),v); ref=[float(r['bjd_tdb']) for r in csv.DictReader(open(D+'transit_times.csv')) if r['object']==obj and r['scatter_group']=='1']
    P=float(v['period_d']); print('shape: distance %.3f star radii, impact %.2f, radius ratio %.4f, limb darkening %.2f'%s)
    for x in S: print('sector or visit %3d  epoch %5d  BJD_TDB %.6f +- %.1f s  from %d transits; minus the file: %+.1f s'%(x['sector'],x['E'],x['t'],x['e'],x['n'],min((((x['t']-q)/P-round((x['t']-q)/P))*P*86400 for q in ref),key=abs)))
