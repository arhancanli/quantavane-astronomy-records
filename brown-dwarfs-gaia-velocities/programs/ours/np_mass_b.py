# the mass table of Gaia for set B and the planet list, asked again after a 503
import sys,json,csv,io; sys.path.insert(0,'PATH_TO_TAP_HELPER'); from tapr import q
ids=json.load(open('data/idsB19.json')); L=','.join(ids); T=json.load(open('data/tabB19.json'))
for k,sql in (('mass',f"select source_id,combination_method,flag,m1,m1_ref,m2,m2_lower,m2_upper,fluxratio,fluxratio_upper,lowmass_candidate_hrd_proba from gaiadr4.nss_masses where source_id in ({L})"),('mass',f"select source_id,combination_method,flag,m1,m1_ref,m2,m2_lower,m2_upper,fluxratio,fluxratio_upper,lowmass_candidate_hrd_proba from gaiadr4.nss_masses_supp where source_id in ({L})"),('exo',f"select * from gaiadr4.gaia_exoplanet_candidates where source_id in ({L})"),('ecl',f"select source_id,frequency from gaiadr4.vari_eclipsing_binary where source_id in ({L})")):
    r=q(sql,500,8,110)
    if r[:3]=='ERR': print('ERR',r[:200]); continue
    x=list(csv.DictReader(io.StringIO(r))); print(k,len(x))
    for y in x: T[y['source_id']].setdefault(k,[]).append({a:b for a,b in y.items() if b!='' and a!='source_id'})
for s in ids:
    o=[]; [o.append(z) for z in T[s].get('mass',[]) if z not in o]; T[s]['mass']=o
json.dump(T,open('data/tabB19.json','w')); print('RESULT massb')
