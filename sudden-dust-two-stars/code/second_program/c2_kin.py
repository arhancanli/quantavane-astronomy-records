"""check2: motion against the rotating disc, and a search for a co-moving group (young cluster) around each claim, own Gaia counts."""
import csv,io,sys,numpy as np; sys.path.insert(0,'astronomy-planets/code'); import tapr
from astropy.coordinates import SkyCoord; import astropy.units as u
P=dict(J195819=(299.58151,37.85290,1.4598,-.700,-1.410,18.70),J085453=(133.72105,-41.44300,.8829,-5.926,7.211,26.95),J184714=(281.80903,19.66650,2.7869,.198,-6.587,-14.46),J201112=(302.80251,40.46440,.7239,-2.755,-3.189,-10.2),J063105=(97.77386,35.62460,.5602,3.656,-1.030,68.4))
Z=dict(J195819=-.0526,J085453=-.0633)   # tentative_parallax_bias of Gaia DR4 for the two stars of the paper; version 1 used 1/parallax. The group search below keeps 1/parallax, as it was run.
A,B=15.3,-11.9; S=(11.1,12.24,7.25)
for n,(ra,de,p,pa,pd,rv) in P.items():
    d=1/(p-Z.get(n,0)); c=SkyCoord(ra*u.deg,de*u.deg,distance=d*u.kpc,pm_ra_cosdec=pa*u.mas/u.yr,pm_dec=pd*u.mas/u.yr).galactic; l,b=c.l.rad,c.b.rad; vl=4.74*d*c.pm_l_cosb.value; vb=4.74*d*c.pm_b.value
    el=(A*np.cos(2*l)+B)*d*np.cos(b)+(S[0]*np.sin(l)-S[1]*np.cos(l)); eb=-A*d*np.sin(2*l)*np.sin(b)*np.cos(b)+(S[0]*np.cos(l)+S[1]*np.sin(l))*np.sin(b)-S[2]*np.cos(b); er=A*d*np.sin(2*l)*np.cos(b)**2-(S[0]*np.cos(l)*np.cos(b)+S[1]*np.sin(l)*np.cos(b)+S[2]*np.sin(b)); print(n,'peculiar speed along l %.0f, b %.0f, line of sight %.0f, together %.1f km/s'%(vl-el,vb-eb,rv-er,np.sqrt((vl-el)**2+(vb-eb)**2+(rv-er)**2)),flush=True)
    d=1/p; r=min(1.5,np.degrees(12/(d*1000))); dv=1.5/(4.74*d); t=tapr.q(f"select ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},{r})) and parallax between {p*.93} and {p*1.07} and parallax_over_error>12 and pmra between {pa-10*dv} and {pa+10*dv} and pmdec between {pd-10*dv} and {pd+10*dv}",20000,4,50)
    if t.startswith('ERR'): print('  group search',t[:80]); continue
    a=np.array([[float(x or 'nan') for x in r_] for r_ in list(csv.reader(io.StringIO(t)))[1:]]); q=np.hypot(a[:,4]-pa,a[:,5]-pd)/dv; h=[int(((q>=i)&(q<i+1)).sum()) for i in range(0,8)]; dens=[round(h[i]/(np.pi*((i+1)**2-i**2)),1) for i in range(8)]; print('   within 12 pc on the sky and 7%% in distance: %d stars; density per ring of 1.5 km/s in motion: %s (a group shows as a peak in the first)'%(len(a),dens),flush=True)
