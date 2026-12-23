import sys; sys.path.insert(0,'code')
from p9lib import *
D2=np.radians; ALL=json.load(open('data/prep.json')); BY={o['name']:o for o in ALL}
OLD='2000 CR105,2003 VB12,2004 VN112,2010 GB174,2012 VP113,2013 FT28,2013 RA109,2013 SY99,2013 UT15,2014 SR349,2015 RX245'.split(',')
NEW='2016 SD106,2017 OF201,2018 VM35,2021 DK18,2021 RR205,2023 KQ14,2024 FX28,2025 LS2'.split(',')
B19='2003 VB12,2004 VN112,2007 TG422,2010 GB174,2012 VP113,2013 FT28,2013 RF98,2013 SY99,2014 FE72,2014 SR349,2015 GT50,2015 KG163,2015 RX245,2015 BP519'.split(',')
SIG=D2(16.); wr=lambda x: np.remainder(x,2*np.pi)
F_=ALL; FJD=np.array([o['jd'] for o in F_]); FL=np.array([o['lon'] for o in F_]); FB=np.array([o['lat'] for o in F_]); FR=np.array([o['r'] for o in F_]); FV=np.array([o['V'] for o in F_]); FN=np.array([o['name'] for o in F_])
def finds(before=None,near=None,rmin=30.,excl=None):
    m=(FR>rmin)&np.isfinite(FV)
    if before: m&=FJD<before
    if near: m&=np.abs(FJD-near)<1.5*365.25
    if excl: m&=FN!=excl
    return np.where(m)[0]
def latdens(b):  # relative number of bodies per area against latitude (Brown 2001: narrow 2.2 deg and wide 17 deg parts), numerically
    global _ld
    if '_ld' not in globals():
        g=np.radians(np.arange(0,90.5,.5)); i=np.radians(np.arange(.05,90,.1)); f=np.sin(i)*(93*np.exp(-i**2/2/D2(2.2)**2)+7*np.exp(-i**2/2/D2(17)**2)); s=np.zeros(len(g))
        for n,bb in enumerate(g): k=i>bb; s[n]=(f[k]/np.sqrt(np.sin(i[k])**2-np.sin(bb)**2+1e-6)).sum()
        _ld=(g,np.maximum(s/s[0],1e-3))
    return np.interp(np.abs(b),*_ld)
NU=np.linspace(0,np.pi,3601)
def cloud(o,idx,rng,n=6000,fixi=True,flat=False,dens=False):
    """n orientations of a body like o that put it on the place of a known find, bright enough"""
    a,e,inc=o['el'][:3]; r=a*(1-e*e)/(1+e*np.cos(NU)); m=o['H']+5*np.log10(r*(r-1)); w=np.ones_like(r) if flat else r*r/1e3; C=np.concatenate([[0],np.cumsum((w[1:]+w[:-1])/2)])
    nm=np.searchsorted(m,FV[idx],side='right')-1; ok=nm>0; k=idx[ok]; nm=nm[ok]; b=np.abs(FB[k]); W=C[nm].copy()
    if dens: W/=latdens(b)
    if fixi:
        s2=np.sin(inc)**2-np.sin(b)**2; W=np.where(b<inc,W/np.sqrt(np.maximum(s2,2*np.sin(inc)*D2(1.)*np.cos(inc)+0*s2)*(s2<2*np.sin(inc)*D2(1.)*np.cos(inc))+s2*(s2>=2*np.sin(inc)*D2(1.)*np.cos(inc))),0)
    else:
        psi=(np.arange(180)+.5)/180*np.pi/2; G=np.exp(-np.arccos(np.clip(np.cos(b)[:,None]*np.cos(psi),-1,1))**2/2/SIG**2); W=W*G.sum(1)
    q=rng.choice(len(k),n,p=W/W.sum()); kk=k[q]; nu=np.interp(rng.random(n)*C[nm[q]],C,NU)*rng.choice([-1,1],n)
    lam=FL[kk]+rng.normal(0,D2(.7),n); be=FB[kk]
    if fixi: ii=np.full(n,inc)
    else:
        c=np.cumsum(G[q],1); j=(rng.random(n)[:,None]*c[:,-1:]>c).sum(1); ps=psi[np.minimum(j,179)]+(rng.random(n)-.5)*np.pi/360; ii=np.arccos(np.cos(be)*np.cos(ps))
    d=rng.random(n)<.5; return four(lam,be,ii,nu,d)+(ii,)
def four(lam,be,ii,nu,d):
    """varpi and node of the real option (column 0) and of its three equally likely partners"""
    s=np.arcsin(np.clip(np.sin(be)/np.sin(ii),-1,1)); vp=[];Om=[]
    for fd,fn in ((0,1),(0,-1),(1,1),(1,-1)):
        dd=np.logical_xor(d,bool(fd)); u=np.where(dd,np.pi-s,s); O=lam-np.arctan2(np.cos(ii)*np.sin(u),np.cos(u)); Om.append(wr(O)); vp.append(wr(O+u-fn*nu))
    return np.array(vp).T,np.array(Om).T
def real(o):
    """the real orientation from the orbit, and its partners seen from the place of discovery"""
    a,e,i,O,w,M,ep=o['el']; u=np.remainder(w+o['f']+np.pi,2*np.pi)-np.pi; v,om=four(np.array([o['lon']]),np.array([o['lat']]),np.array([i]),np.array([o['f']]),np.array([np.abs(u)>np.pi/2]))
    err=np.degrees(max(abs(np.angle(np.exp(1j*(v[0,0]-O-w)))),abs(np.angle(np.exp(1j*(om[0,0]-O)))))); assert err<2.5,(o['name'],err)
    return v[0],om[0]
def xypq(e,i,v,O):
    s=np.sqrt(1-e*e); x=np.sqrt(2*(1-s)); p=np.sqrt(2*s*(1-np.cos(i))); return np.array([x*np.cos(v),x*np.sin(v),p*np.cos(O),p*np.sin(O)])
# hypothesis grid
GM=np.radians(np.arange(0,360,7.5)); GK=np.arange(0,4.01,.25); TH=np.array([(m,k) for m in GM for k in GK]); NB=48; BC=(np.arange(NB)+.5)*2*np.pi/NB
def loglik_grid(o,cl,v,O):
    s=np.sin(o['el'][2])/np.sin(SIG); H=np.histogram2d(cl[0][:,0],cl[1][:,0],bins=NB,range=[[0,2*np.pi]]*2)[0]; H/=H.sum()
    A=np.exp(TH[:,1:]*np.cos(BC-TH[:,:1])); B=np.exp(s*TH[:,1:]*np.cos(BC-TH[:,:1])); return TH[:,1]*np.cos(v-TH[:,0]),s*TH[:,1]*np.cos(O-TH[:,0]),np.log(A@H@B.T)
def posterior(objs,cls):
    L=np.zeros((len(TH),len(TH)))
    for o,c in zip(objs,cls): v,O=real(o); a,b,n=loglik_grid(o,c,v[0],O[0]); L+=a[:,None]+b[None,:]-n
    P=np.exp(L-L.max()); ev=np.log(P.mean())+L.max(); return P/P.sum(),ev,L
def draw(P,n,rng):
    q=rng.choice(P.size,n,p=P.ravel()); a,b=np.unravel_index(q,P.shape); j=lambda: rng.uniform(-D2(3.75),D2(3.75),n)
    return np.stack([TH[a,0]+j(),TH[a,1],TH[b,0]+j(),TH[b,1]],1)
def lf(th,v,O,s): return th[:,1]*np.cos(np.subtract.outer(v,th[:,0]))+s*th[:,3]*np.cos(np.subtract.outer(O,th[:,2]))  # shape v.shape + (n theta,)
def lme(x,ax=-1): m=x.max(ax,keepdims=True); return (np.log(np.exp(x-m).mean(ax,keepdims=True))+m).squeeze(ax)
