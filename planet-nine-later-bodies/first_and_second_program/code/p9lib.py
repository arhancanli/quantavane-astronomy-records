"""Shared pieces: JPL orbits -> barycentric elements, place and brightness at discovery. Ecliptic J2000, au, days."""
import json,re,numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel
from astropy.utils import iers
iers.conf.auto_download=False
K2=0.01720209895**2; MTOT=1.00134198  # sun plus planets, solar masses
EPS=np.radians(84381.448/3600); RX=np.array([[1,0,0],[0,np.cos(EPS),np.sin(EPS)],[0,-np.sin(EPS),np.cos(EPS)]])
def fl(x):
    try: return float(x)
    except (TypeError,ValueError): return np.nan
def load(p='data/sbdb_tno_20261223.json'):
    j=json.load(open(p)); f=j['fields']; return [dict(zip(f,r)) for r in j['data']]
def desig(r):
    m=re.findall(r'\(?(\d{4} [A-Z]{2}\d*)\)?',r['full_name']); return m[-1] if m else None
def desig_date(d):
    """middle of the half month coded in a provisional designation"""
    y=int(d[:4]); k='ABCDEFGHJKLMNOPQRSTUVWXY'.index(d[5]); return Time('%04d-%02d-%02d'%(y,k//2+1,8 if k%2==0 else 23)).jd
def kep(M,e):
    M=np.remainder(M+np.pi,2*np.pi)-np.pi; E=np.where(np.abs(M)<.05,M/(1-e+1e-9),M+.85*e*np.sign(M)); E=np.clip(E,-np.pi,np.pi)
    for _ in range(60): 
        d=(E-e*np.sin(E)-M)/(1-e*np.cos(E)); d=np.clip(d,-.5,.5); E=E-d
    return E
def rot(i,O,w):
    ci,si,cO,sO,cw,sw=np.cos(i),np.sin(i),np.cos(O),np.sin(O),np.cos(w),np.sin(w)
    P=np.array([cO*cw-sO*sw*ci,sO*cw+cO*sw*ci,sw*si]); Q=np.array([-cO*sw-sO*cw*ci,-sO*sw+cO*cw*ci,cw*si]); return P,Q
def el2sv(a,e,i,O,w,M,mu):
    E=kep(M,e); P,Q=rot(i,O,w); n=np.sqrt(mu/a**3); b=np.sqrt(1-e*e); r=1-e*np.cos(E)
    return a*((np.cos(E)-e)*P+b*np.sin(E)*Q), a*n/r*(-np.sin(E)*P+b*np.cos(E)*Q)
def sv2el(x,v,mu):
    r=np.sqrt((x*x).sum(0)); v2=(v*v).sum(0); rv=(x*v).sum(0); a=1/(2/r-v2/mu); h=np.cross(x,v,axis=0); hn=np.sqrt((h*h).sum(0))
    ev=np.cross(v,h,axis=0)/mu-x/r; e=np.sqrt((ev*ev).sum(0)); i=np.arccos(h[2]/hn); O=np.arctan2(h[0],-h[1])
    nh=np.array([np.cos(O),np.sin(O),0*O]); m=np.cross(h/hn,nh,axis=0); w=np.arctan2((ev*m).sum(0),(ev*nh).sum(0))
    ec=1-r/a; es=rv/np.sqrt(mu*np.abs(a)); E=np.arctan2(es,ec); return a,e,i,O,w,E-es
_c={}
def sun(jd):
    k=round(float(jd),2)
    if k not in _c:
        p,v=get_body_barycentric_posvel('sun',Time(k,format='jd',scale='tdb'),ephemeris='builtin'); _c[k]=(RX@p.xyz.to_value('au'),RX@v.xyz.to_value('au/d'))
    return _c[k]
def earth(jd):
    k=-round(float(jd),2)
    if k not in _c:
        p,v=get_body_barycentric_posvel('earth',Time(-k,format='jd',scale='tdb'),ephemeris='builtin'); _c[k]=RX@p.xyz.to_value('au')
    return _c[k]
def bary(r):
    a,e,i,O,w,M,ep=[fl(r[k]) for k in ('a','e','i','om','w','ma','epoch')]
    x,v=el2sv(a,e,*np.radians([i,O,w,M]),K2); s=sun(ep); return sv2el(x+s[0],v+s[1],K2*MTOT)+(ep,)
def at(el,jd):
    """heliocentric ecliptic longitude, latitude, distance; barycentric distance and true anomaly; Earth distance"""
    a,e,i,O,w,M,ep=el; x,v=el2sv(a,e,i,O,w,M+np.sqrt(K2*MTOT/a**3)*(jd-ep),K2*MTOT); rb=np.sqrt((x*x).sum()); f=np.arctan2((x*v).sum()*np.sqrt(a*(1-e*e)/(K2*MTOT)),a*(1-e*e)-rb)
    g=x-sun(jd)[0]; r=np.sqrt((g*g).sum()); d=x-earth(jd); D=np.sqrt((d*d).sum()); return dict(lon=np.arctan2(x[1],x[0]),lat=np.arcsin(x[2]/rb),rb=rb,f=f,r=r,D=D)
