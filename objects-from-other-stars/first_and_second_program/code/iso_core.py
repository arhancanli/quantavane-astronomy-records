"""Program 1. Interstellar objects through the Solar System: orbits, light, surveys. Units au, day, mag."""
import numpy as np
GM=0.01720209895**2; KMS=1/1731.456836805   # km/s -> au/day
EPS=np.radians(23.4392911)
def earth(mjd):
    "Earth, ecliptic J2000, au (mean Kepler elements, good to 0.001 au)"
    T=(np.asarray(mjd,float)-51544.5)/36525; M=np.radians(357.52911+35999.05029*T); L=np.radians(280.46646+36000.76983*T-1.39697*T)
    C=np.radians(1.914602*np.sin(M)+0.019993*np.sin(2*M)+0.000289*np.sin(3*M)); lam=L+C+np.pi; e=0.016708634
    r=1.000001018*(1-e*e)/(1+e*np.cos(M+C)); return np.stack([r*np.cos(lam),r*np.sin(lam),0*r],-1)
# galactic (U to centre, V rotation, W north) -> equatorial J2000 -> ecliptic
A=np.array([[-0.0548755604,0.4941094279,-0.8676661490],[-0.8734370902,-0.4448296300,-0.1980763734],[-0.4838350155,0.7469822445,0.4559837762]])
RX=np.array([[1,0,0],[0,np.cos(EPS),np.sin(EPS)],[0,-np.sin(EPS),np.cos(EPS)]]); GAL2ECL=RX@A
KIN={'G':((31.,23.,16.),(10.,15.,7.)),          # G/K stars about 5 Gyr: dispersions, Sun's motion against them (V includes the drift)
     'young':((12.,11.,9.),(10.,11.,7.)), 'M':((38.,26.,20.),(10.,18.,7.))}
def draw_v(n,rng,kin='G'):
    s,sun=KIN[kin]; return ((rng.normal(size=(n,3))*s-np.array(sun))@GAL2ECL.T)*KMS
def draw(n,Q,rng,kin='G'):
    """n passing objects with perihelion below Q; returns orbit parts and w: objects per day per unit density (au^-3), each."""
    V=draw_v(4*n+1000,rng,kin); v=np.linalg.norm(V,axis=1); W=np.pi*v*(Q*Q+2*GM*Q/v**2); mean=W.mean()
    i=rng.choice(len(v),n,p=W/W.sum()); V=V[i]; v=v[i]; u=V/v[:,None]; b=np.sqrt(rng.random(n)*(Q*Q+2*GM*Q/v**2))
    r=rng.normal(size=(n,3)); r-=(r*u).sum(1)[:,None]*u; bh=r/np.linalg.norm(r,axis=1)[:,None]
    a=GM/v**2; e=np.sqrt(1+(b/a)**2); s=b/a; P=(u+s[:,None]*bh)/e[:,None]; S=(-bh+s[:,None]*u)/e[:,None]
    return dict(a=a,b=b,e=e,P=P,S=S,nn=v**3/GM,q=a*(e-1),v=v/KMS),mean/n
def pos(o,dt,i=slice(None)):
    M=o['nn'][i]*dt; e=o['e'][i]; F=np.arcsinh(M/e); 
    F=np.where(np.abs(M)<4*e,np.sign(M)*np.minimum(np.abs(F)+.3,np.abs(np.cbrt(6*np.abs(M)))+.0),np.sign(M)*np.log(2*np.abs(M)/e+1.8))
    for _ in range(12): F=F-(e*np.sinh(F)-F-M)/(e*np.cosh(F)-1)
    return (o['a'][i]*(e-np.cosh(F)))[...,None]*o['P'][i]+(o['b'][i]*np.sinh(F))[...,None]*o['S'][i]
def tin(o,R):
    "days from perihelion until distance R (0 if q>R)"
    c=np.clip(o['e']-0,1,None); ch=np.maximum((R/o['a']+1)/o['e'],1); F=np.arccosh(ch); return (o['e']*np.sinh(F)-F)/o['nn']
def light(r,D,ph,active):
    "magnitude minus H.  inert: H,G law G=0.15, active: 5 log D + 10 log r + 0.035 mag/deg (a comet)"
    if active: return 5*np.log10(D)+10*np.log10(r)+0.035*ph
    t=np.tan(np.radians(ph)/2); p1=np.exp(-3.33*t**.63); p2=np.exp(-1.87*t**1.22); return 5*np.log10(r*D)-2.5*np.log10(np.maximum(.85*p1+.15*p2,1e-9))
def sky(X,mjd):
    "geocentric ra, dec (deg), r, Delta, phase, elongation, ecliptic lat"
    E=earth(mjd); g=X-E; D=np.linalg.norm(g,axis=-1); r=np.linalg.norm(X,axis=-1); R=np.linalg.norm(E,axis=-1)
    ph=np.degrees(np.arccos(np.clip((r*r+D*D-R*R)/(2*r*D),-1,1))); el=np.degrees(np.arccos(np.clip((R*R+D*D-r*r)/(2*R*D),-1,1)))
    q=g@RX; ra=np.degrees(np.arctan2(q[...,1],q[...,0]))%360; dec=np.degrees(np.arcsin(np.clip(q[...,2]/D,-1,1))); return ra,dec,r,D,ph,el
def rate(ra1,de1,ra2,de2,dt):
    "deg/day"
    a1,d1,a2,d2=map(np.radians,(ra1,de1,ra2,de2)); h=np.sin((d2-d1)/2)**2+np.cos(d1)*np.cos(d2)*np.sin((a2-a1)/2)**2; return np.degrees(2*np.arcsin(np.sqrt(np.clip(h,0,1))))/dt
def trail(rt,texp,seeing,mode='snr'):
    "magnitudes lost by a trail: 'det' = plain point-source filter, 'snr' = the light of the whole trail is used (Jones et al. 2018)"
    x=rt*texp/seeing/24; return 1.25*np.log10(1+(0.42*x*x/(1+0.003*x) if mode=='det' else 0.67*x*x/(1+1.16*x)))
def glat(ra,dec):
    a,d=np.radians(ra),np.radians(dec); return np.degrees(np.arcsin(np.sin(d)*np.sin(np.radians(27.12825))+np.cos(d)*np.cos(np.radians(27.12825))*np.cos(a-np.radians(192.85948))))
# old surveys: share of the reachable sky searched per night (area/night * clear share / 13000 deg2), V limit for a slow point, dec range, least elongation, exposure, seeing
S=dict(PS1a=dict(p=1000*.60*.35/13000,V=21.9,dec=(-30,90),el=75,t=45,s=1.2),   # 2010-2013: a third of the time in moving-object mode
 PS1=dict(p=1000*.60/13000,V=21.9,dec=(-40,90),el=70,t=45,s=1.2), PS2=dict(p=1000*.60/13000,V=21.9,dec=(-48,90),el=70,t=45,s=1.2),
 G96a=dict(p=250*.65/13000,V=21.3,dec=(-25,90),el=70,t=30,s=2.),G96=dict(p=900*.65/13000,V=21.3,dec=(-25,90),el=70,t=30,s=2.), V703=dict(p=3000*.65/15000,V=19.6,dec=(-28,90),el=65,t=30,s=3.),
 ATN=dict(p=.65*.45,V=19.4,dec=(-45,90),el=60,t=30,s=4.), ATS=dict(p=.65*.45,V=19.4,dec=(-90,40),el=60,t=30,s=4.), ZTF=dict(p=.6*.33,V=20.4,dec=(-28,90),el=60,t=30,s=2.))
EPOCH={'2010.5-2014.0':(3.5,['PS1a','G96a','V703']),'2014.0-2017.8':(3.8,['PS1','G96a','V703','ATN']),
 '2017.8-2020.0':(2.2,['PS1','G96','V703','ATN','ZTF']),'2020.0-2022.0':(2.0,['PS1','PS2','G96','V703','ATN','ZTF']),'2022.0-2026.98':(4.98,['PS1','PS2','G96','V703','ATN','ATS','ZTF'])}
def hazard(s,V,dec,el,b,rt,moon,mode='snr'):
    k=S[s]; ok=(dec>k['dec'][0])&(dec<k['dec'][1])&(el>k['el']); m=V+trail(rt,k['t'],k['s'],mode)+np.where(moon,1.0,0.)
    eff=0.85/(1+np.exp((m-k['V'])/0.15)); return np.where(ok,k['p']*np.where(np.abs(b)<12,.4,1.)*eff,0.)
def reach(H,mlim,active):
    "largest useful r"
    r=np.linspace(1.02,40,4000); m=H+light(r,np.maximum(r-1,.02),0*r,active); g=r[m<mlim]; return float(g[-1]) if len(g) else 1.05
def old_rates(H,active,n,seed,kin='G',T=1095.):
    """finds per year for unit density of objects of magnitude H exactly: each survey alone and each epoch together"""
    rng=np.random.default_rng(seed); R=reach(H,22.3,active); o,w=draw(n,R,rng,kin); tp=60000+T*rng.random(n); tb=tin(o,R)
    L={s:np.zeros(n) for s in S}; first=None
    step=2.0 if tb.max()>400 else 1.0
    for d in np.arange(-tb.max(),tb.max()+step,step):
        i=np.nonzero(np.abs(d)<tb)[0]
        if len(i)==0: continue
        t=tp[i]+d; X=pos(o,np.full(len(i),d),i); ra,dec,r,D,ph,el=sky(X,t); V=H+light(r,D,ph,active); k=(V<22.5)&(el>55)
        if not k.any(): continue
        j=i[k]; X2=pos(o,np.full(len(j),d+.05),j); ra2,dec2=sky(X2,t[k]+.05)[:2]; rt=rate(ra[k],dec[k],ra2,dec2,.05); b=glat(ra[k],dec[k])
        moon=((t[k]-60000)%29.53)<8     # eight bright nights a month: one magnitude lost
        for s in S: L[s][j]+=step*np.log1p(-hazard(s,V[k],dec[k],el[k],b,rt,moon))
    f=365.25*w; res={s:f*np.sum(1-np.exp(L[s])) for s in S}
    for ep,(yr,ss) in EPOCH.items(): res[ep]=f*np.sum(1-np.exp(sum(L[s] for s in ss)))
    return res,(res['2017.8-2020.0']/np.sqrt(max(1,np.sum(1-np.exp(sum(L[s] for s in EPOCH['2017.8-2020.0'][1])))))) 
if __name__=='__main__':
    import time; t0=time.time(); rng=np.random.default_rng(1)
    # check 1: density inside 3 au from the flow picture against Liouville; check 2: energy
    o,w=draw(200000,3.,rng); tb=tin(o,3.); N=np.sum(2*tb)*w; V=draw_v(200000,rng); v2=(V**2).sum(1)
    r=np.linspace(.002,3,3000); dens=np.array([np.sqrt(1+2*GM/x/v2).mean() for x in r]); Nl=np.trapezoid(4*np.pi*r*r*dens,r)
    print('objects inside 3 au per unit density: flow %.2f, phase space %.2f, without gravity %.2f'%(N,Nl,4/3*np.pi*27))
    d=rng.uniform(-400,400,200000); X=pos(o,d); X2=pos(o,d+.001); sp=np.linalg.norm(X2-X,axis=1)/.001; rr=np.linalg.norm((X+X2)/2,axis=1); print('energy, worst relative error',np.max(np.abs(sp**2-2*GM/rr-(o['v']*KMS)**2)/(sp**2)))
    print('mean speed at infinity %.1f km/s; Earth 2017-10-14'%o['v'].mean(),earth(58040.),'%.1f s'%(time.time()-t0))
    t0=time.time(); print({k:round(float(x),2) for k,x in old_rates(22.1,False,20000,3)[0].items()},'%.1f s'%(time.time()-t0))
