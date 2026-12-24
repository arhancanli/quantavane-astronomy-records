import csv,sys,io,collections; sys.path.insert(0,'PATH_TO_TAP_HELPER')
from tapr import q
R=list(csv.DictReader(open('../release/tables/older_velocities.csv'))); b=','.join(r['gaia_dr4'] for r in R)
K={x['source_id']:x for x in csv.DictReader(io.StringIO(q(f"select source_id,gaia_candidate_id,p_dark,m2_dark,strict_sample,periodogram_log10fap from gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 where source_id in ({b})",200,3,90)))}
print(len(K),collections.Counter(((K.get(r['gaia_dr4'],{}).get('gaia_candidate_id') or '-')[:11],r['passes']) for r in R))
for r in R:
    k=K.get(r['gaia_dr4'],{})
    if 'BDASOI' in (k.get('gaia_candidate_id') or ''): print(k['gaia_candidate_id'],r['name'],r['known_host'],'P',r['period_d'],r['epochs'],'f',r['f'],r['f_error'],r['passes'],'m',r['mass_mjup'],'pd',k['p_dark'][:5],'fap',k['periodogram_log10fap'][:5])
