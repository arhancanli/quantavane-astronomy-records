"""hours of darkness (Sun below -15 deg) with the star higher than a given altitude, own formulas for Sun and sidereal time. args: output csv"""
import sys,csv,math,datetime as dt
RA,DE=144.590,-31.188; R=math.radians; S=(('La Silla, Chile',-29.257,-70.738,30),('La Palma, Canaries',28.760,-17.879,20),('La Palma, Canaries',28.760,-17.879,25))
def alt(jd,lat,lon,ra,de): g=(280.46061837+360.98564736629*(jd-2451545))%360; h=R(g+lon-ra); return math.degrees(math.asin(math.sin(R(lat))*math.sin(R(de))+math.cos(R(lat))*math.cos(R(de))*math.cos(h)))
def sun(jd): n=jd-2451545; g=R(357.528+.9856003*n); L=280.46+.9856474*n+1.915*math.sin(g)+.02*math.sin(2*g); e=R(23.439); l=R(L); return math.degrees(math.atan2(math.cos(e)*math.sin(l),math.cos(l)))%360,math.degrees(math.asin(math.sin(e)*math.sin(l)))
out=[]
for k in range(-1,10):
    d=dt.date(2027,2,15)+dt.timedelta(14*k); D=[d]+([dt.date(2027,5,1)] if d==dt.date(2027,4,26) else [])
    for d in D:
        jd0=2461406.5+(d-dt.date(2027,1,1)).days; row=[d.isoformat(),jd0]
        for nm,lat,lon,a0 in S:
            mid=jd0-lon/360   # local midnight at the start of the date
            h=sum(alt(mid+m/1440,lat,lon,*sun(mid+m/1440))<-15 and alt(mid+m/1440,lat,lon,RA,DE)>a0 for m in range(-720,720,5))/12; row.append(round(h,1))
        row.append(round(max(alt(jd0+m/1440,28.76,-17.879,RA,DE) for m in range(0,1440,5)),1)); out.append(row)
w=csv.writer(open(sys.argv[1],'w')); w.writerow('date_2027 jd hours_LaSilla_above30 hours_LaPalma_above20 hours_LaPalma_above25 highest_LaPalma'.split()); w.writerows(out)
for r in out: print(*r)
