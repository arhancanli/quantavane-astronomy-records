"""Program B, tools: star-profile weights with a constant background fitted at the same time, running-median detrending, weighted least squares.
Written without reading program A; nothing is shared with it."""
import os,numpy as np
from scipy.special import erf; from scipy.ndimage import median_filter; from scipy.optimize import minimize_scalar
H=os.path.dirname(os.path.abspath(__file__)); D=os.path.join(H,'..','data',''); S=os.path.join(H,'..','stamps',''); tau=2*np.pi; RA,DE=109.238631,-37.473775
def prf(n,x,y,s=.8):
    """share of a round Gaussian star image that falls in each pixel"""
    e=lambda c:.5*(erf((np.arange(n)+.5-c)/s/2**.5)-erf((np.arange(n)-.5-c)/s/2**.5)); return np.outer(e(y),e(x))
def bary(t,ra=RA,de=DE):
    """time at the spacecraft (taken as the Earth's centre, right within 1.3 s) -> barycentre of the solar system"""
    from astropy.time import Time; from astropy.coordinates import get_body_barycentric; k=np.linspace(np.nanmin(t),np.nanmax(t),80); p=get_body_barycentric('earth',Time(k+2457000.,format='jd',scale='tdb')).xyz.to_value('km'); a,d=np.radians(ra),np.radians(de)
    return t+np.interp(t,k,(np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)])@p)/299792.458/86400)
def load(f): z=np.load(f); z={k:z[k] for k in z.files}; z['t']=bary(z['t']); return z
def weights(z,x=None,y=None,s=.8,R=3.2):
    n=z['F'].shape[1]; x=float(z['x']) if x is None else x; y=float(z['y']) if y is None else y; P=prf(n,x,y,s); Y,X=np.mgrid[:n,:n]; m=np.hypot(X-round(x),Y-round(y))<=R
    w=np.where(m,P-P[m].mean(),0); return w/(w*P).sum()
def series(z,w,hp=.5,clip=5):
    F=z['F'].astype('f8'); T=z['t']; ok=np.isfinite(F).all((1,2))&(np.abs(F).sum((1,2))>0)&np.isfinite(T); f=np.full(len(T),np.nan); f[ok]=(F[ok]*w).sum((1,2))
    dt=float(z['dt']); k=int(round(hp/dt))|1; g=f.copy(); g[~ok]=np.nanmedian(f); seg=np.cumsum(np.r_[0,np.diff(T)>.2]); base=np.full(len(T),np.nan)
    for s in np.unique(seg):
        i=np.where(seg==s)[0]
        if len(i)>=k//2: base[i]=median_filter(g[i],min(k,len(i)//2*2-1),mode='nearest')
    r=f-base; kk=max(5,int(round(.25/dt))|1); sc=1.4826*median_filter(np.where(np.isfinite(r),np.abs(r-np.nanmedian(r)),9e9),kk,mode='nearest'); sc=np.maximum(sc,.7*np.nanmedian(sc[np.isfinite(r)])); q=np.isfinite(r)&(np.abs(r)<clip*np.minimum(sc,9e8))&(sc<2.5*np.nanmedian(sc))
    w=1/sc[q]; return T[q],r[q],w/np.sqrt((w**2).mean())
def lin(t,r,fs,wt=None):
    """constant plus one sine and cosine for each frequency; coefficients, covariance, model"""
    A=np.column_stack([np.ones(len(t))]+[g(tau*f*t) for f in fs for g in (np.cos,np.sin)]); w=np.ones(len(t)) if wt is None else wt
    c,_,_,_=np.linalg.lstsq(A*w[:,None],r*w,rcond=None); m=A@c; s2=((r-m)**2*w*w).sum()/(len(t)-A.shape[1]); return c,np.linalg.inv((A*w[:,None]).T@(A*w[:,None]))*s2,m
def ls(t,r,fr,wt):
    from astropy.timeseries import LombScargle; return LombScargle(t,r,1/wt).power(fr,normalization='standard',method='fast',assume_regular_frequency=True)
def ff(t,r,wt,f0,h=.02):
    """best frequency near f0, its error, the gain in chi^2"""
    ch=lambda f: ((r-lin(t,r,[f],wt)[2])**2*wt*wt).sum(); g=np.arange(f0-h,f0+h+1e-9,h/40); v=[ch(f) for f in g]; j=int(np.argmin(v)); b=minimize_scalar(ch,bounds=(g[max(j-1,0)],g[min(j+1,len(g)-1)]),method='bounded',options=dict(xatol=1e-7)); f=b.x; s2=b.fun/(len(t)-4); d=2e-4; cur=(ch(f+d)+ch(f-d)-2*b.fun)/d**2/2
    return f,np.sqrt(s2/cur),((((r-np.average(r,weights=wt*wt))**2*wt*wt).sum())-b.fun)/s2
def curves():
    """the light curves of program B: from data/curve_b_sNNN.csv if they are there, else measured from the stamps"""
    L={}
    for s,dt in ((7,1800),(33,600),(34,600),(61,200),(87,200),(88,200),(109,200),(110,200)):
        f=D+'curve_b_s%03d.csv'%s
        if not os.path.exists(f): z=load(S+'j0716_s%03d.npz'%s); t,r,w=series(z,weights(z)); np.savetxt(f,np.c_[t,r,w],fmt=['%.6f','%.3f','%.4f'],delimiter=',',header='bjd_tdb_minus_2457000,flux_e_per_s,weight',comments='')
        t,r,w=np.loadtxt(f,delimiter=',',skiprows=1).T; L[s]=dict(t=t,r=r,w=w,dt=dt/86400)
    return L
