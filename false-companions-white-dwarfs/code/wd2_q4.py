import sys; sys.path.insert(0,'.'); from wd2_schema import run; import csv
I='(470826482637310848,3320184202856435840,1711005951573009792,2552928187080872832,5717278911884258176)'
print(run('five_cand','select * from gaiadr4.gaia_exoplanet_candidates where source_id in '+I)[:3000])
for t in ('nss_masses','nss_masses_supp'): print(t,run('five_'+t,'select * from gaiadr4.%s where source_id in %s'%(t,I))[:1500])
run('five_src','select source_id,ra,dec,phot_g_mean_mag,parallax,pm,radial_velocity,rv_used_in_astrometry,astrometry_origin,ruwe,non_single_star,rv_invalid_reason from gaiadr4.gaia_source where source_id in '+I); print(open('data/five_src.csv').read())
run('five_rvs','select source_id,radial_velocity_single,radial_velocity_single_error,radial_velocity_single_is_valid,rv_invalid_reason,rv_nb_transits,rv_template_teff,rv_template_logg,external_apparent_grvs,rv_min,rv_max from gaiadr4.all_source_rvs where source_id in '+I); print(open('data/five_rvs.csv').read())
run('count_tabs',"select 'orb' as t,count(*) as n from gaiadr4.nss_two_body_orbit where rv_used_in_astrometry is not null and rv_used_in_astrometry<>0"); print(open('data/count_tabs.csv').read())
