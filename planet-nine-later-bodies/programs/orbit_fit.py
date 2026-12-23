"""Orbits of three Rubin bodies from the observations printed in two public deposits.
Own program: motion under the Sun and the four giant planets (positions from astropy), light time, place of the telescope on the Earth.
Run in the release folder: python programs/orbit_fit.py      (about a minute; needs numpy, scipy, astropy)
Reads data/observations_three_bodies.csv, writes results/orbit_fit.json and prints a summary."""
import csv,json,sys,numpy as np,warnings; warnings.filterwarnings('ignore')
from astropy.time import Time
from astropy.coordinates import get_body_barycentric,get_body_barycentric_posvel
from astropy.utils import iers; iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='ignore' if hasattr(iers.conf,'iers_degraded_accuracy') else None
from scipy.optimize import least_squares
K2=0.01720209895**2; C=299792.458*86400/149597870.7; AS=206264.806
GM={'jupiter':1/1047.348644,'saturn':1/3497.9018,'uranus':1/22902.98,'neptune':1/19412.26}; GS=1+1/6023600.+1/408523.72+1/328900.56+1/3098703.6; MT=GS+sum(GM.values())   # inner planets added to the Sun
SITE={'X05':(289.25058,.864981,-.500958),'W84':(289.193583,.865010,-.500906),'807':(289.1941,.865012,-.500901),'T14':(204.53044,.941713,.337237),'568':(204.5278,.94171,.33725),'T09':(204.52398,.941702,.337209)}
EC=np.radians(84381.448/3600); RX=np.array([[1,0,0],[0,np.cos(EC),np.sin(EC)],[0,-np.sin(EC),np.cos(EC)]])
def observer(jd,code):
    t=Time(jd,format='jd',scale='utc'); e=get_body_barycentric('earth',t,ephemeris='builtin').xyz.to_value('au'); lon,c,s=SITE[code]
    d=jd-2451545.; st=np.radians((280.46061837+360.98564736629*d+lon)%360); T=d/36525; g=6378.137/149597870.7*np.array([c*np.cos(st),c*np.sin(st),s])
    z=np.radians(np.array([2306.2181*T,2306.2181*T,2004.3109*T])/3600); cz,sz,ct,st_=np.cos(z[0]),np.sin(z[0]),np.cos(z[2]),np.sin(z[2])   # precession from date to J2000, first order is enough
    g=np.array([g[0]*ct+g[2]*st_,g[1],-g[0]*st_+g[2]*ct]); a=-(z[0]+z[1]); g=np.array([g[0]*np.cos(a)-g[1]*np.sin(a),g[0]*np.sin(a)+g[1]*np.cos(a),g[2]]); return e+g
class Field:
    """positions of the Sun and the planets on the half steps of the integration"""
    def __init__(s,t0,t1,h):
        s.h=h; s.n=int(np.ceil((t1-t0)/h)); s.t0=t0; s.g=t0+np.arange(2*s.n+1)*h/2; t=Time(s.g,format='jd',scale='tdb'); s.P=[(m,get_body_barycentric(b,t,ephemeris='builtin').xyz.to_value('au').T) for b,m in [('sun',GS)]+list(GM.items())]
    def acc(s,k,x):
        a=0
        for m,p in s.P: d=p[k]-x; a=a+m*d/(d*d).sum(-1,keepdims=True)**1.5
        return K2*a
def run(F,k0,x,v,sign): # Runge-Kutta 4 for a batch of starts, from half step k0 (even) to an end
    X=[x]; V=[v]; h=F.h*sign; ks=[k0]; k=k0
    while 0<=k+2*sign<=2*F.n:
        a1=F.acc(k,x); a2=F.acc(k+sign,x+h/2*v); a3=F.acc(k+sign,x+h/2*(v+h/2*a1)); a4=F.acc(k+2*sign,x+h*(v+h/2*a2)); xn=x+h*v+h*h/6*(a1+a2+a3); v=v+h/6*(a1+2*a2+2*a3+a4); x=xn; k+=2*sign; X.append(x); V.append(v); ks.append(k)
    return ks,X,V
def orbit(F,k0,x,v,t): # positions at times t (batch, len t, 3) by cubic Hermite interpolation
    a=run(F,k0,x,v,-1); b=run(F,k0,x,v,1); X=np.array(a[1][::-1]+b[1][1:]); V=np.array(a[2][::-1]+b[2][1:]); g=F.g[::2]; i=np.clip(np.searchsorted(g,t)-1,0,len(g)-2); h=F.h; s=(t-g[i])/h; s=s[:,None,None]
    return ((1+2*s)*(1-s)**2*X[i]+s*(1-s)**2*h*V[i]+s*s*(3-2*s)*X[i+1]+s*s*(s-1)*h*V[i+1])
def elements(x,v):
    mu=K2*MT; x=RX@x; v=RX@v; r=np.linalg.norm(x); a=1/(2/r-v@v/mu); h=np.cross(x,v); e=np.cross(v,h)/mu-x/r; E=np.linalg.norm(e); O=np.arctan2(h[0],-h[1]); nd=np.array([np.cos(O),np.sin(O),0]); w=np.arctan2(e@np.cross(h/np.linalg.norm(h),nd),e@nd); return np.array([a,a*(1-E),E,np.degrees(np.arccos(h[2]/np.linalg.norm(h))),np.degrees(O)%360,np.degrees(w)%360,np.degrees(O+w)%360])
def fit(D,sig,use=None,h=20.):
    """D: jd utc, ra, dec (rad), code"""
    jd=np.array([d[0] for d in D]); ra=np.array([d[1] for d in D]); de=np.array([d[2] for d in D]); O=np.array([observer(d[0],d[3]) for d in D]); tt=Time(jd,format='jd',scale='utc').tdb.jd; use=np.ones(len(D),bool) if use is None else use
    F=Field(tt.min()-60,tt.max()+40,h); i0=int(np.argmax(jd)); k0=2*int(round((tt[i0]-F.t0)/h)); n=np.array([np.cos(de[i0])*np.cos(ra[i0]),np.cos(de[i0])*np.sin(ra[i0]),np.sin(de[i0])]); e1=np.array([-np.sin(ra[i0]),np.cos(ra[i0]),0]); e2=np.cross(n,e1); vs=np.sqrt(K2/50)
    def start(p): p=np.atleast_2d(p); m=n+p[:,:1]*e1+p[:,1:2]*e2; m/=np.linalg.norm(m,axis=1,keepdims=True); return O[i0]+m*p[:,2:3]*50,vs*(p[:,3:4]*e1+p[:,4:5]*e2+p[:,5:6]*n)
    def sky(p): # residuals for a batch
        x,v=start(p); t=tt-np.linalg.norm(x[0]-O[i0])/C; t=np.repeat(t[:,None],len(x),1)
        X=orbit(F,k0,x,v,t[:,0]); V=(orbit(F,k0,x,v,t[:,0]+.5)-orbit(F,k0,x,v,t[:,0]-.5)); rho=np.linalg.norm(X-O[:,None],axis=2)
        for _ in range(2): Y=X+V*(tt[:,None]-rho/C-t)[...,None]; rho=np.linalg.norm(Y-O[:,None],axis=2)
        d=Y-O[:,None]; r=np.angle(np.exp(1j*(np.arctan2(d[...,1],d[...,0])-ra[:,None])))*np.cos(de)[:,None]; q=np.arcsin(d[...,2]/rho)-de[:,None]; return np.concatenate([r,q])*AS
    W=np.concatenate([use/sig,use/sig])
    def f(p): return sky(p)[:,0]*W
    dp=np.array([1e-6,1e-6,1e-4,1e-4,1e-4,1e-4])
    def jac(p): s=sky(np.concatenate([p+np.diag(dp),p-np.diag(dp)])); return (s[:,:6]-s[:,6:])/(2*dp)*W[:,None]
    best=None
    for d0 in (.8,1.,1.3):
        s=least_squares(f,[0,0,d0,0.,0.,0.],jac=jac,method='lm',max_nfev=300); best=s if best is None or s.cost<best.cost else best
    x,v=start(best.x); el=elements(x[0],v[0]); J_=np.array([(elements(*[z[0] for z in start(best.x+q)])-elements(*[z[0] for z in start(best.x-q)]))/(2*q.max()) for q in np.diag(dp)]).T; cov=np.linalg.inv(best.jac.T@best.jac); se=np.sqrt(np.diag(J_@cov@J_.T)); res=sky(best.x)[:,0]; m=len(D); R=np.hypot(res[:m],res[m:]); return el,se,R,2*best.cost,F.g[k0]
def opps(jd): # seasons: gaps of more than 120 days
    j=np.sort(jd); return 1+int((np.diff(j)>120).sum())
if __name__=='__main__':
    B={}
    for r in csv.DictReader(l for l in open('data/observations_three_bodies.csv') if not l.startswith('#')): B.setdefault(r['body'],[]).append((float(r['jd_utc']),np.radians(float(r['ra_deg'])),np.radians(float(r['dec_deg'])),r['site'],float(r['sigma_arcsec'])))
    out={}; nm=['a','q','e','i','node','peri','varpi']
    for b,D in B.items():
        D.sort(); sg=np.array([d[4] for d in D]); jd=np.array([d[0] for d in D]); rubin=jd>Time('2026-01-01').jd; el,se,R,chi,ep=fit(D,sg); o={k:[round(float(x),5),float('%.2g'%y)] for k,x,y in zip(nm,el,se)}
        o.update(observations=len(D),seasons=opps(jd),arc_years=round((jd.max()-jd.min())/365.25,2),rms_arcsec=round(float(np.sqrt((R**2).mean()/2)),3),worst_arcsec=round(float(R.max()),2),chi2=round(float(chi),1),epoch=float(ep))
        # leave each season out in turn and predict it
        s=np.concatenate([[0],np.cumsum(np.diff(jd)>120)]); lo=[]
        for k in range(s.max()+1):
            u=s!=k
            if opps(jd[u])<2: continue
            e2,_,R2,_,_=fit(D,sg,u); lo.append([str(Time(jd[~u].mean(),format='jd').iso[:7]),int((~u).sum()),round(float(np.median(R2[~u])),2),round(float(e2[6]),2)])
        o['season_left_out: month, positions, median miss in arcsec, varpi without it']=lo; out[b]=o; print(b,json.dumps(o),flush=True)
    json.dump(out,open('results/orbit_fit.json','w'),indent=1); print('RESULT',len(out),'bodies')
