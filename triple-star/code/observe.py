"""TESS field test from the official pointing table; times and heights for the observing card. geometry only, no heavy work"""
import numpy as np,json,warnings; warnings.filterwarnings('ignore')
from astropy.time import Time; from astropy.coordinates import SkyCoord,EarthLocation,AltAz,get_sun,get_body; import astropy.units as u; from astropy.utils import iers; iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='ignore' 
ra,de=216.84146617,-82.49878378
def field(cr,cd,roll,r=ra,d=de):
    a,b,A,B=map(np.radians,(cr,cd,r,d)); z=np.sin(b)*np.sin(B)+np.cos(b)*np.cos(B)*np.cos(A-a); x=np.cos(B)*np.sin(A-a); y=np.cos(b)*np.sin(B)-np.sin(b)*np.cos(B)*np.cos(A-a); t=np.radians(roll); X,Y=x/z,y/z; return np.degrees(np.arctan(X*np.cos(t)-Y*np.sin(t))),np.degrees(np.arctan(X*np.sin(t)+Y*np.cos(t))),np.degrees(np.arccos(z))
T={100:[(171.88,-41.46,296.53),(194.15,-61.36,134.29),(251.44,-70.27,187.40)],101:[(197.12,-51.89,297.73),(231.12,-70.22,148.05),(303.95,-68.82,217.35)],102:[(228.76,-60.37,307.55),(284.10,-72.46,179.13),(340.57,-60.80,231.85)],103:[(269.50,-63.95,327.47),(328.67,-66.46,202.01),(5.45,-50.96,234.)],104:[(310.89,-60.43,347.75),(357.5,-56.84,208.16),(26,-41.28,230.08)],105:[(343.49,-51.67,357.83),(19.73,-46.57,205.65),(45.61,-32.84,222.47)],111:[(115.94,-19.98,314.5),(136.51,-35.79,144.3),(165.26,-46.62,163.54)],112:[(136.64,-26.16,305.37),(155.9,-44.47,136.72),(188.87,-57.03,162.68)],113:[(158.3,-35.25,298.64),(178.15,-54.96,132.99),(222.79,-66.75,172.63)],114:[(182.61,-46.2,296.22),(208.57,-65.77,138.17),(275.74,-70.8,201.56)],115:[(208.03,-11.93,338.53),(231.71,-19.55,165.05),(257.16,-23.86,174.6)]}
print('TESS field angles (x,y inside +-12 deg = seen; control: S101 camera 3 is a known yes, S100 a known no)')
for s,c in T.items(): print(s,' '.join('cam%d x %.1f y %.1f sep %.1f %s;'%(i+2,*field(*q),'IN' if max(map(abs,field(*q)[:2]))<12 else 'out') for i,q in enumerate(c)))
star=SkyCoord(ra*u.deg,de*u.deg); I=json.load(open('data/inner_421.json')); P,T0=I['P'],I['T0']
geo=EarthLocation.from_geodetic(0,0)
def utc(btjd): # barycentric TDB -> UTC seen at Earth
    t=Time(2457000+btjd,format='jd',scale='tdb',location=geo); return (t-t.light_travel_time(star,kind='barycentric')).utc
S={'Las Campanas/La Silla, Chile':(-29.01,-70.70,2380),'Cerro Tololo, Chile':(-30.17,-70.8,2200),'El Sauce, Chile':(-30.47,-70.76,1570),'Sutherland, S.Africa':(-32.38,20.81,1800),'Siding Spring, Australia':(-31.27,149.07,1165),'Hobart, Tasmania':(-42.43,147.29,600),'Mt John, New Zealand':(-43.99,170.46,1030)}
E=json.load(open('data/predict.json')) if __import__('os').path.exists('data/predict.json') else {}
for nm,(a,m,b) in E.items():
    print('==',nm,'start',utc(a).iso[:16],'min',utc(m).iso[:16],'end',utc(b).iso[:16],'UTC; light travel correction %.1f min'%((utc(m).jd-(2457000+m))*1440))
    n=np.arange(np.floor((a-3-T0)/P),np.ceil((b+3-T0)/P)+1); print('   ordinary eclipses (start / mid / end UTC):',' ; '.join(f'{utc(T0+k*P-.105).iso[:16]} / {utc(T0+k*P).iso[11:16]} / {utc(T0+k*P+.105).iso[5:16]}' for k in n if a-3<T0+k*P<b+3))
    g=Time(utc(m).jd+np.arange(-.75,.75,1/144),format='jd',scale='utc'); moon=get_body('moon',Time(utc(m).jd,format='jd')); sun=get_sun(Time(utc(m).jd,format='jd')); print('   moon distance %.0f deg, lit %.0f%%'%(moon.separation(star).deg,50*(1-np.cos(moon.separation(sun).rad))))
    for k,(la,lo,h) in S.items():
        L=EarthLocation.from_geodetic(lo,la,h); f=AltAz(obstime=g,location=L); al=star.transform_to(f).alt.deg; so=get_sun(g).transform_to(f).alt.deg; dk=so<-15; ii=np.nonzero(dk)[0]
        if len(ii):
            for w in np.split(ii,np.nonzero(np.diff(ii)>1)[0]+1):
                t0,t1=g[w[0]],g[w[-1]]
                ov=max(0,(min(t1.jd,utc(b).jd)-max(t0.jd,utc(a).jd))*24); print(f'   {k:28s} dark {t0.iso[5:16]} to {t1.iso[5:16]} UTC, height {al[w].min():.0f}-{al[w].max():.0f} deg, hours of the dip in the dark {ov:.1f}, minimum in the dark {"YES" if t0.jd<utc(m).jd<t1.jd else "no"}')
