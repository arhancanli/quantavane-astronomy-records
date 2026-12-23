"""Downloads from the Gaia archive (TAP), one query at a time: every orbit and acceleration solution of DR4 whose star is near and fast enough that a wrong velocity of 1000 km/s would bend its path by more than 0.02 mas/yr2, with every velocity Gaia has for it."""
import sys,os,time; sys.path.insert(0,'.'); from wd2_schema import run
S="s.pm,s.parallax as s_plx,s.pmra as s_pmra,s.pmdec as s_pmdec,s.phot_g_mean_mag as g,s.bp_rp,s.ruwe as s_ruwe,s.radial_velocity as rv_pub,s.radial_velocity_error as rv_pub_error,s.rv_used_in_astrometry as rv_source"
V="v.radial_velocity_single as rv1,v.radial_velocity_single_error as rv1_error,v.radial_velocity_single_is_valid as rv1_valid,v.rv_invalid_reason as rv1_reason,v.radial_velocity_sys as rvsys"
ORB="o.nss_dummy"
def tab(t,cols,cut): return "select o.source_id,o.solution_type,o.parallax,o.pmra,o.pmdec,o.rv_used,%s,%s,%s from gaiadr4.%s o join gaiadr4.gaia_source s on s.source_id=o.source_id left join gaiadr4.all_source_rvs v on v.source_id=o.source_id where %s"%(cols,S,V,t,cut)
CO="sqrt(o.pmra*o.pmra+o.pmdec*o.pmdec)*o.parallax>9780"        # 2*mu*plx*v/(4.7405*206265000) > 0.02 at v=1000 km/s
AC="o.rv_used_in_astrometry,o.significance,o.gof,o.acceleration_ra,o.acceleration_dec,o.acceleration_ra_error,o.acceleration_dec_error,o.derivative_acceleration_ra,o.derivative_acceleration_dec,o.ra,o.dec"
OE="o.significance,o.gof,o.period,o.period_error,o.eccentricity,o.t_periastron,o.arg_periastron,o.semi_major_axis,o.inclination,o.pos_ascending_node,o.a_thiele_innes,o.b_thiele_innes,o.f_thiele_innes,o.g_thiele_innes,o.center_of_mass_velocity,o.ra,o.dec"
J=[('acc','nss_acceleration_astro',AC,CO),('acc_supp','nss_acceleration_astro_supp',AC,CO),('orb','nss_two_body_orbit','o.rv_used_in_astrometry,'+OE,CO),('orb_supp','nss_two_body_orbit_supp','o.rv_used_in_astrometry,'+OE,CO),
 ('mul','nss_multiple_orbits','o.period2,o.eccentricity2,o.t_periastron2,o.arg_periastron2,o.semi_major_axis2,o.inclination2,o.pos_ascending_node2,o.a_thiele_innes2,o.b_thiele_innes2,o.f_thiele_innes2,o.g_thiele_innes2,o.acceleration_ra,o.acceleration_dec,o.acceleration_ra_error,o.acceleration_dec_error,o.derivative_acceleration_ra,o.derivative_acceleration_dec,'+OE,CO),
 ('mul_supp','nss_multiple_orbits_supp','o.period2,o.eccentricity2,o.t_periastron2,o.arg_periastron2,o.semi_major_axis2,o.inclination2,o.pos_ascending_node2,o.a_thiele_innes2,o.b_thiele_innes2,o.f_thiele_innes2,o.g_thiele_innes2,o.acceleration_ra,o.acceleration_dec,o.acceleration_ra_error,o.acceleration_dec_error,o.derivative_acceleration_ra,o.derivative_acceleration_dec,'+OE,CO),
 ('vim','nss_vim_fl','o.significance,o.gof',CO)]
if __name__=='__main__':
    for n,t,c,w in J:
        p='data/dr4_%s.csv'%n
        if os.path.exists(p) and open(p).read(3)!='ERR': continue
        run('dr4_'+n,tab(t,c,w),200000,280)
    for n,t in (('pair','nss_resolved_pair'),('pair_supp','nss_resolved_pair_supp')):
        p='data/dr4_%s.csv'%n
        if os.path.exists(p) and open(p).read(3)!='ERR': continue
        run('dr4_'+n,"select o.source_id,o.source_id_secondary,o.solution_type,o.parallax,o.pmra_primary,o.pmdec_primary,o.pmra_barycentre,o.pmdec_barycentre,o.acceleration_ra_primary,o.acceleration_dec_primary,o.acceleration_ra_primary_error,o.acceleration_dec_primary_error,o.acceleration_ra_diff,o.acceleration_dec_diff,o.acceleration_ra_diff_error,o.acceleration_dec_diff_error,o.perspective_accel_in_primary,o.perspective_accel_in_secondary,o.rv_used,o.rv_primary_used_in_astrometry,o.rv_secondary_used_in_astrometry,"+S+","+V+",s2.radial_velocity as rv_pub2,s2.phot_g_mean_mag as g2,v2.radial_velocity_single as rv2,v2.radial_velocity_single_is_valid as rv2_valid,v2.rv_invalid_reason as rv2_reason from gaiadr4.%s o join gaiadr4.gaia_source s on s.source_id=o.source_id join gaiadr4.gaia_source s2 on s2.source_id=o.source_id_secondary left join gaiadr4.all_source_rvs v on v.source_id=o.source_id left join gaiadr4.all_source_rvs v2 on v2.source_id=o.source_id_secondary where s.pm*s.parallax>9780"%t,200000,280)
    print('RESULT done',time.strftime('%H:%M:%S'))
