"""orbit of 2018 VM35 from what was public on 20 Aug 2021 (observations to 28 Dec 2019) and from all; barycentric two-body, own fit"""
import json,numpy as np,warnings; warnings.filterwarnings('ignore')
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel
from astropy.utils import iers; iers.conf.auto_download=False
from scipy.optimize import least_squares
mu=0.01720209895**2*1.00134198; ec=np.radians(84381.448/3600); R=np.array([[1,0,0],[0,np.cos(ec),np.sin(ec)],[0,-np.sin(ec),np.cos(ec)]])
SITE={'568':(204.5278,.94171,.33725),'304':(289.2980,.875516,-.481685)}
def load(o):
    t=json.load(open('data/mpc/%s.json'%o)); t=(t[0] if isinstance(t,list) else t)['OBS80']; r=[]
    for l in t.split('\n'):
        if len(l)<80 or l[14] in 'sv' or l[77:80] not in SITE: continue
        y,m,d=l[15:19],l[20:22],float(l[23:32]); T=Time('%s-%s-01'%(y,m),scale='utc'); T=Time(T.jd+d-1,format='jd',scale='utc'); ra=(float(l[32:34])+float(l[35:37])/60+float(l[38:44])/3600)*15; de=(float(l[45:47])+float(l[48:50])/60+float(l[51:56])/3600)*(-1 if l[44]=='-' else 1)
        p,_=get_body_barycentric_posvel('earth',T,ephemeris='builtin'); lon,c,s=SITE[l[77:80]]; st=np.radians((280.46061837+360.98564736629*(T.jd-2451545)+lon)%360); g=p.xyz.to_value('au')+6378.14/149597870.7*np.array([c*np.cos(st),c*np.sin(st),s]); r.append((T.tdb.jd,np.radians(ra),np.radians(de),*g))
    return np.array(sorted(r))
def prop(x0,v0,dt):
    r0=np.linalg.norm(x0); a=x0*(-mu/r0**3); # short arc: Taylor to sixth order through f and g series
    u=mu/r0**3; p=x0@v0/r0**2; q=(v0@v0)/r0**2-u; f=1-u*dt**2/2+u*p*dt**3/2+(3*u*q-15*u*p*p+u*u)*dt**4/24; g=dt-u*dt**3/6+u*p*dt**4/4; return f[:,None]*x0+g[:,None]*v0
def fit(D,o0):
    t0=D[0,0]; C=299792.458*86400/149597870.7
    def res(p):
        l,b,r=p[:3]; n=np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)]); e1=np.array([-np.sin(l),np.cos(l),0]); e2=np.cross(n,e1); x=n*r*50; v=(p[3]*n+p[4]*e1+p[5]*e2)*np.sqrt(mu/50); X=prop(x,v,D[:,0]-t0-r*50/C)-D[:,3:6]; ra=np.arctan2(X[:,1],X[:,0]); de=np.arcsin(X[:,2]/np.linalg.norm(X,axis=1)); return np.concatenate([np.angle(np.exp(1j*(ra-D[:,1])))*np.cos(de),de-D[:,2]])*206265/.15
    s=least_squares(res,[D[0,1],D[0,2],o0/50,0.,.7,.1],x_scale=[1e-4,1e-4,.02,.05,.02,.02],method='lm',max_nfev=4000); return s,res
def el(p):
    l,b,r=p[:3]; n=np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)]); e1=np.array([-np.sin(l),np.cos(l),0]); e2=np.cross(n,e1); x=R@(n*r*50); v=R@((p[3]*n+p[4]*e1+p[5]*e2)*np.sqrt(mu/50)); a=1/(2/np.linalg.norm(x)-v@v/mu); h=np.cross(x,v); ev=np.cross(v,h)/mu-x/np.linalg.norm(x); e=np.linalg.norm(ev); O=np.arctan2(h[0],-h[1]); nd=np.array([np.cos(O),np.sin(O),0]); w=np.arctan2(ev@np.cross(h/np.linalg.norm(h),nd),ev@nd); return a,a*(1-e),np.degrees(np.arccos(h[2]/np.linalg.norm(h))),np.degrees(O)%360,np.degrees(O+w)%360
D=load('2018_VM35'); rng=np.random.default_rng(1)
for lab,k in (('public by May 2020 (to 28 Dec 2019)',D[:,0]<Time('2020-02-01').jd),('all',D[:,0]>0)):
    d=D[k]; best=min((fit(d,o)[0] for o in (45,55,65)),key=lambda s:s.cost); a=el(best.x); n=len(d); print(lab,'obs',n,'arc %d d'%(d[-1,0]-d[0,0]),'rms %.3f arcsec'%(np.sqrt(2*best.cost/2/n)*.15),'a %.0f q %.2f i %.2f node %.1f varpi %.1f'%a)
    Cv=np.linalg.pinv(best.jac.T@best.jac); S=rng.multivariate_normal(best.x,Cv,3000); E=np.array([el(p) for p in S]); A=np.where(E[:,0]<0,1e6,E[:,0]); print('   a 2.5..97.5 percent %.0f..%.0f, q %.2f..%.2f, inside the 2021 cut %.2f'%(*np.percentile(A,[2.5,97.5]),*np.percentile(E[:,1],[2.5,97.5]),((A>150)&(A<1000)&(E[:,1]>42)).mean()))
