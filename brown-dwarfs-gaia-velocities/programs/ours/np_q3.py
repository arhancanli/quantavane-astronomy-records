import sys; sys.path.insert(0,'PATH_TO_TAP_HELPER')
from tapr import q
exec(open('code/np_q2.py').read().split("t=0")[0].split("import q\n")[1])
M="m.m1,m.m1_ref,m.combination_method,m.m2,m.m2_lower,m.m2_upper,m.fluxratio_upper,m.exoplanet_candidate_hrd_proba as pexo,m.lowmass_candidate_hrd_proba as plow"
for n,t,w in [('bd_a','nss_two_body_orbit','s.phot_g_mean_mag<11'),('bd_b','nss_two_body_orbit','s.phot_g_mean_mag between 11 and 12.5'),('bd_c','nss_two_body_orbit','s.phot_g_mean_mag between 12.5 and 13.5'),('bd_s','nss_two_body_orbit_supp','s.phot_g_mean_mag<13.5')]:
    r=q(f"select m.source_id,{M},{O},{G} from gaiadr4.nss_masses as m join gaiadr4.{t} as o using (source_id) join gaiadr4.gaia_source as s using (source_id) where m.m2_lower<0.08 and {w}",100000,3,170); open(f'data/{n}.csv','w').write(r); print('##',n,len(r.splitlines()),r[:400] if r[:3]=='ERR' else '',flush=True)
print('RESULT q3 done')
