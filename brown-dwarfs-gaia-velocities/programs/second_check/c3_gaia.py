# Gaia's own tables for all 265 stars (one query at a time), and the planet and brown dwarf lists
import sys,csv,io,json; sys.path.insert(0,'PATH_TO_TAP_HELPER')
from tapr import q
ids=[r['gaia_dr4'] for r in csv.DictReader(open('../release/tables/all_265_stars.csv'))]; b=','.join(ids)
r=q(f"select * from gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 where source_id in ({b})",900,3,90); open('k1a0_265.csv','w').write(r); print(r[:80] if r[:3]=='ERR' else r.count('\n')-1)


