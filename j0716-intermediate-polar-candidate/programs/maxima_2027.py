"""Predicted times of maximum light from 1 January to 31 March 2027, in UTC at the Earth's centre, with the height of the star at three observatories.
A maximum is marked for a site if the star is more than 30 degrees up and the Sun more than 18 degrees below the horizon.
Writes tables/maxima_2027.csv (every maximum) and tables/nights_2027.csv (one row for each night and site). usage: python maxima_2027.py"""
import csv,os,json,numpy as np,warnings; warnings.simplefilter('ignore')
from astropy.time import Time; from astropy.coordinates import SkyCoord,EarthLocation,AltAz,get_sun; import astropy.units as u; from astropy.utils import iers; iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='ignore'
T=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','tables',''); T0,P=2460618.94788,0.033263242; star=SkyCoord(109.238631,-37.473775,unit='deg'); geo=EarthLocation.from_geocentric(0,0,0,unit='m')
SITES=dict(Chile=(-29.2563,-70.7380,2380,'La Silla'),South_Africa=(-32.3783,20.8105,1798,'Sutherland'),Australia=(-31.2733,149.0644,1165,'Siding Spring')); O={k:EarthLocation.from_geodetic(v[1]*u.deg,v[0]*u.deg,v[2]*u.m) for k,v in SITES.items()}
a,b=[Time(s,scale='utc') for s in ('2027-01-01','2027-04-01')]; E=np.arange(int((a.tdb.jd-.02-T0)/P)-1,int((b.tdb.jd+.02-T0)/P)+2); bjd=T0+P*E
t=Time(bjd,format='jd',scale='tdb',location=geo); ltt=t.light_travel_time(star); g=(t-ltt).utc; k=(g>=a)&(g<b); E,bjd,g=E[k],bjd[k],g[k]; g=Time(g.jd1,g.jd2,format='jd',scale='utc'); g.precision=0; iso=g.iso
def heights(tt): 
    s=get_sun(tt); r={}
    for n,o in O.items(): f=AltAz(obstime=tt,location=o); r[n]=(star.transform_to(f).alt.deg,s.transform_to(f).alt.deg)
    return r
H=heights(g)
with open(T+'maxima_2027.csv','w') as f:
    w=csv.writer(f); w.writerow(['cycle','bjd_tdb','utc_geocentre']+[x+n for n in O for x in ('height_deg_','good_')]); [w.writerow([E[i],'%.5f'%bjd[i],iso[i]]+[v for n in O for v in ('%.0f'%H[n][0][i],int(H[n][0][i]>30 and H[n][1][i]<-18))]) for i in range(len(E))]
fine=a+np.arange(0,90,1/1440.)*u.day; Hf=heights(fine); R=[]
for n in O:
    lon=SITES[n][1]; night=np.floor(fine.jd+lon/360-0.0).astype(int); ok=(Hf[n][0]>30)&(Hf[n][1]<-18); gn=np.floor(g.jd+lon/360).astype(int); gok=(H[n][0]>30)&(H[n][1]<-18)
    for d in np.unique(night):
        i=np.where((night==d)&ok)[0]
        if len(i)<5: continue
        q=np.where((gn==d)&gok)[0]; ev=Time(d,format='jd').iso[:10]; hm=lambda x: Time(round(x.jd*1440)/1440,format='jd',scale='utc').iso[11:16]
        R.append((ev,n,SITES[n][3],fine[max(i[0]-1,0)].iso[:16],fine[min(i[-1]+1,len(fine)-1)].iso[:16],'%.1f'%((i[-1]-i[0]+2)/60),len(q),iso[q[0]] if len(q) else '',iso[q[-1]] if len(q) else ''))
R.sort(); 
with open(T+'nights_2027.csv','w') as f: w=csv.writer(f); w.writerow(['evening_date','country','site','from_utc','to_utc','hours','maxima','first_maximum_utc','last_maximum_utc']); w.writerows(R)
print('maxima',len(E),'first',iso[0],'last',iso[-1],'nights',len(R)); [print(r) for r in R if r[0][8:] in('01','15')]; print('RESULT maxima_2027')
