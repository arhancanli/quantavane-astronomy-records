"""When to look: transits and velocity extremes after 1 January 2027, in UTC as seen from the Earth, with errors (at least 3 minutes for a transit: the spread between three separate clocks).   python bd_dates.py   (needs astropy)"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from bdmodel import *
from astropy.time import Time; from astropy.coordinates import SkyCoord,EarthLocation,AltAz,get_sun; import astropy.units as u; from astropy.utils import iers; iers.conf.auto_download=False; iers.conf.auto_max_age=None; iers.conf.iers_degraded_accuracy='warn'
import warnings; warnings.filterwarnings('ignore')
c=SkyCoord(346.4008852*u.deg,-30.5266247*u.deg); geo=EarthLocation.from_geocentric(0,0,0,unit=u.m)
def utc(b): t=Time(2457000+b,format='jd',scale='tdb',location=geo); return (t-t.light_travel_time(c)).utc
SITES=dict(Paranal=(-24.63,-70.40,2600),LaSilla=(-29.26,-70.73,2400),LaPalma=(28.76,-17.88,2390),Sutherland=(-32.38,20.81,1760),SidingSpring=(-31.27,149.07,1150),MaunaKea=(19.82,-155.47,4200)); LOC={a:EarthLocation(lat=x[0]*u.deg,lon=x[1]*u.deg,height=x[2]*u.m) for a,x in SITES.items()}
def sites(t,span):
    """places where the star stands above 30 degrees in the dark (Sun below -12) within +-span days of t"""
    o=[]; g=t+np.arange(-span,span+.001,1/72)*u.day; s=get_sun(g)
    for a,L in LOC.items():
        F=AltAz(obstime=g,location=L); k=(c.transform_to(F).alt.deg>30)&(s.transform_to(F).alt.deg<-12)
        if k.sum()>=2: o.append('%s %s'%(a,g[k][k.sum()//2].iso[5:16]))
    return '; '.join(o)
D={m:table('posterior_%s.csv'%m) for m in('ecc','circ')}; col=lambda m,a: np.array([float(r[a]) for r in D[m]])
off={}
for m in D:
    P,T0,e,w,K=[col(m,a) for a in('period_d','transit_time_btjd','eccentricity','omega_deg','K_km_s')]; w=np.radians(w); f0=np.pi/2-w
    def M(f): E=2*np.arctan2(np.sqrt(1-e)*np.sin(f/2),np.sqrt(1+e)*np.cos(f/2)); return E-e*np.sin(E)
    off[m]={k:np.mod(M(f)-M(f0),2*np.pi)/2/np.pi*P for k,f in(('approach',np.pi-w),('recession',-w))}
    for k,x in off[m].items(): q=np.percentile(x,[15.87,50,84.13]); print(m,'fastest',k,'%.2f d after a transit (%.2f to %.2f)'%(q[1],q[0],q[2]))
    print(m,'difference of the two extremes 2K = %.1f (%.1f to %.1f) km/s'%tuple(np.percentile(2*K,[50,15.87,84.13])))
P,T0=col('ecc','period_d'),col('ecc','transit_time_btjd'); lo,hi=Time('2027-01-01').jd-2457000,Time('2027-07-01').jd-2457000; R=[]
for n in range(int(np.ceil((lo-np.median(T0))/np.median(P)))-1,int((hi-np.median(T0))/np.median(P))+1):
    for kind in('transit','approach','recession'):
        x=T0+n*P+(0 if kind=='transit' else off['ecc'][kind]); q=np.percentile(x,[15.87,50,84.13]); tb=q[1]
        if not lo<=tb<hi: continue
        z='' if kind=='transit' else utc(np.median(col('circ','transit_time_btjd')+n*col('circ','period_d')+off['circ'][kind])).iso[:16]
        t=utc(tb); R.append((tb,dict(event=kind,utc=t.iso[:16],error_hours='%.2f'%max((q[2]-q[0])/2*24,.05 if kind=='transit' else 0),bjd_tdb='%.4f'%(2457000+tb),utc_if_circular=z,seen_in_the_dark_from=sites(t,.07 if kind=='transit' else .30))))
R.sort(key=lambda a:a[0])
with open(os.path.join(TAB,'dates_2027.csv'),'w') as f: q=csv.DictWriter(f,list(R[0][1])); q.writeheader(); q.writerows([r for _,r in R])
for _,r in R:
    if r['event']=='transit' and r['utc']<'2027-02' or r['seen_in_the_dark_from'] or r['utc']<'2027-01-16': print(*r.values(),sep=' | ')
print('RESULT dates',len(R),'seen somewhere in the dark',sum(bool(r['seen_in_the_dark_from']) for _,r in R))
