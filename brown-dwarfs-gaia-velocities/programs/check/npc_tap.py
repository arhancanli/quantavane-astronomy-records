import sys,csv,io; sys.path.insert(0,'PATH_TO_TAP_HELPER')
from tapr import q
from npc_vel import IDS,NM
b=','.join(IDS)
r=q("select table_name,description from tap_schema.tables where table_name like 'gaiadr4.nss%validation%' or table_name like 'gaiadr4.%candidate%' or table_name like 'gaiadr4.%brown%' or table_name like 'gaiadr4.%substellar%' or table_name like 'gaiadr4.%asoi%'",50,3,90); print(r[:1800])
r=q(f"select * from gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 where source_id in ({b})",50,3,90); open('gaia_k1a0.csv','w').write(r)
if r[:3]=='ERR': print(r[:400]); sys.exit()
R=list(csv.DictReader(io.StringIO(r))); print(len(R),'rows; columns',list(R[0].keys()))
for x in R: print(NM[IDS.index(x['source_id'])],{k:v[:9] for k,v in x.items() if v and any(w in k.lower() for w in('dark','bright','prob','mass','m2','asoi','name','cand','strict','class'))})
