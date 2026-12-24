import numpy as np
def earth_xyz(jd):
    """heliocentric position of the Earth in AU, equatorial J2000 (low precision, Astronomical Almanac: 1e-4 AU)"""
    n=np.asarray(jd)-2451545.0; g=np.radians(357.528+.9856003*n); L=np.radians(280.460+.9856474*n)+np.radians(1.915*np.sin(g)+.020*np.sin(2*g)); L=L-np.radians(3.82394e-5*n); R=1.00014-.01671*np.cos(g)-.00014*np.cos(2*g); e=np.radians(23.4393); return -R*np.cos(L),-R*np.sin(L)*np.cos(e),-R*np.sin(L)*np.sin(e)
def btjd(mjd_utc,ra,dec,tdb=69.18):
    """BTJD (TDB) from MJD UTC; light time to the SUN (HJD), the Sun-barycentre part (<5 s ... 8 s) is left out"""
    jd=np.asarray(mjd_utc)+2400000.5; x,y,z=earth_xyz(jd); a,d=np.radians(ra),np.radians(dec); return jd-2457000+tdb/86400+(x*np.cos(d)*np.cos(a)+y*np.cos(d)*np.sin(a)+z*np.sin(d))*499.00478/86400
