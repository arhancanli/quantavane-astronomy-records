"""Second download: smaller effects (0.003 to 0.02 mas/yr2 and more) for solutions whose used velocity is not the published one; and every star of gaia_source whose straight-line solution used a velocity it does not publish."""
import os,sys; sys.path.insert(0,'.'); from wd2_get import *
P="(s.radial_velocity is null or abs(s.radial_velocity-o.rv_used_in_astrometry)>20) and sqrt(o.pmra*o.pmra+o.pmdec*o.pmdec)*o.parallax*abs(o.rv_used_in_astrometry)>1.467e6"
for n,t,c in (('low_acc','nss_acceleration_astro',AC),('low_acc_supp','nss_acceleration_astro_supp',AC),('low_orb','nss_two_body_orbit','o.rv_used_in_astrometry,'+OE),('low_orb_supp','nss_two_body_orbit_supp','o.rv_used_in_astrometry,'+OE)):
    if not os.path.exists('data/dr4_%s.csv'%n) or open('data/dr4_%s.csv'%n).read(3)=='ERR': run('dr4_'+n,tab(t,c,P),200000,280)
run('dr4_single',"select s.source_id,"+S+",s.astrometry_origin,"+V+" from gaiadr4.gaia_source s left join gaiadr4.all_source_rvs v on v.source_id=s.source_id where s.rv_used_in_astrometry is not null and (s.radial_velocity is null or abs(s.radial_velocity-s.rv_used_in_astrometry)>20) and s.parallax>5 and s.pm*s.parallax*abs(s.rv_used_in_astrometry)>2.445e6",200000,280)
print('RESULT done')
