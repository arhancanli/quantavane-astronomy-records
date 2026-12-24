import sys; sys.path.insert(0,'PATH_TO_TAP_HELPER')
from tapr import q
exec(open('code/np_q2.py').read().split("t=0")[0].split("import q\n")[1])
M="m.m1,m.m1_ref,m.combination_method,m.m2,m.m2_lower,m.m2_upper,m.fluxratio_upper,m.exoplanet_candidate_hrd_proba as pexo,m.lowmass_candidate_hrd_proba as plow"
r=q("select s.source_id,o.*,s.phot_g_mean_mag as g,s.bp_rp from gaiadr4.gaia_exoplanet_candidates as e join gaiadr4.nss_multiple_orbits as o using (source_id) join gaiadr4.gaia_source as s using (source_id)",9000,3,170); open('data/exo_multi.csv','w').write(r); print('multi',len(r.splitlines()),r[:300] if r[:3]=='ERR' else '',flush=True)
for n,a,b in [('bd_d',13.5,14.2),('bd_e',14.2,14.7),('bd_f',14.7,15.1)]:
    r=q(f"select m.source_id,{M},{O},{G} from gaiadr4.nss_masses as m join gaiadr4.nss_two_body_orbit as o using (source_id) join gaiadr4.gaia_source as s using (source_id) where m.m2_lower<0.08 and s.phot_g_mean_mag>{a} and s.phot_g_mean_mag<={b}",150000,3,200); open(f'data/{n}.csv','w').write(r); print('##',n,len(r.splitlines()),r[:300] if r[:3]=='ERR' else '',flush=True)
print('RESULT q4 done')
