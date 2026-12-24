import sys; sys.path.insert(0,'PATH_TO_TAP_HELPER')
from tapr import q
O="o.solution_type as st,o.subtype,o.period,o.period_error,o.eccentricity,o.eccentricity_error,o.t_periastron,o.t_periastron_error,o.a_thiele_innes as ai,o.b_thiele_innes as bi,o.f_thiele_innes as fi,o.g_thiele_innes as gi,o.a_thiele_innes_error as aie,o.b_thiele_innes_error as bie,o.f_thiele_innes_error as fie,o.g_thiele_innes_error as gie,o.semi_major_axis as sma,o.semi_major_axis_error as smae,o.inclination,o.semi_amplitude_primary as k1,o.semi_amplitude_primary_error as k1e,o.center_of_mass_velocity as v0,o.significance,o.gof,o.tuwe,o.flags,o.rv_used,o.parallax as plx,o.pmra,o.pmdec,o.ra,o.dec"
G="s.phot_g_mean_mag as g,s.bp_rp,s.radial_velocity as rv,s.radial_velocity_error as rve"
t=0
for n,s in [('exo_orb',f"select e.source_id,{O},{G} from gaiadr4.gaia_exoplanet_candidates as e join gaiadr4.nss_two_body_orbit as o using (source_id) join gaiadr4.gaia_source as s using (source_id)"),
 ('exo_orbs',f"select e.source_id,{O},{G} from gaiadr4.gaia_exoplanet_candidates as e join gaiadr4.nss_two_body_orbit_supp as o using (source_id) join gaiadr4.gaia_source as s using (source_id)"),
 ('exo_mass',"select m.* from gaiadr4.gaia_exoplanet_candidates as e join gaiadr4.nss_masses as m using (source_id)"),
 ('low_mass',"select * from gaiadr4.nss_masses where m2_lower<0.08"),
 ('rvc',"select * from gaiadr4.rv_combined_orbital_solutions")]:
    r=q(s,60000,3,100); open(f'data/{n}.csv','w').write(r); print('##',n,len(r.splitlines()),r[:300] if r[:3]=='ERR' else '',flush=True)
