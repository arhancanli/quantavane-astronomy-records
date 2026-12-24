# Gaia's own tables for every star of a list, neighbours, 2MASS Ks and APOGEE parameters.  usage: np_tables.py IDSFILE SRCFILE OUT
import sys,json,csv,io,urllib.request,urllib.parse,time,math; sys.path.insert(0,'PATH_TO_TAP_HELPER'); from tapr import q
ids=json.load(open(sys.argv[1])); src={r['source_id']:r for f in sys.argv[2].split(',') for r in csv.DictReader(open(f)) if r['source_id'] in ids}; out={s:{} for s in ids}; L=','.join(ids)
def rows(sql,n=3000):
    r=q(sql,n,4,110)
    if r[:3]=='ERR': print('ERR',r[:200]); return []
    return list(csv.DictReader(io.StringIO(r)))
for nm,sql in [('k1',f"select * from gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 where source_id in ({L})"),('mass',f"select source_id,combination_method,flag,m1,m1_ref,m2,m2_lower,m2_upper,fluxratio,fluxratio_upper,exoplanet_candidate_hrd_proba,lowmass_candidate_hrd_proba from gaiadr4.nss_masses where source_id in ({L})"),('orb',f"select source_id,solution_type,period,period_error,significance from gaiadr4.nss_two_body_orbit where source_id in ({L})"),('exo',f"select * from gaiadr4.gaia_exoplanet_candidates where source_id in ({L})"),('ecl',f"select source_id,frequency from gaiadr4.vari_eclipsing_binary where source_id in ({L})"),('var',f"select source_id,best_class_name from gaiadr4.vari_classifier_result where source_id in ({L})")]:
    r=rows(sql); print(nm,len(r),flush=True)
    for x in r: out[x['source_id']].setdefault(nm,[]).append({k:v for k,v in x.items() if v!='' and k!='source_id'})
for s in ids:
    a=src[s]; r=rows(f"select source_id,ra,dec,phot_g_mean_mag,parallax from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{a['ra']},{a['dec']},0.00084))",50); out[s]['nb']=[(x['source_id'],round(3600*math.hypot((float(x['ra'])-float(a['ra']))*math.cos(math.radians(float(a['dec']))),float(x['dec'])-float(a['dec'])),2),x['phot_g_mean_mag'][:5],x['parallax'][:5]) for x in r if x['source_id']!=s]
    dt=-17.5/3.6e6; ra=float(a['ra'])+float(a['pmra'] or 0)*dt/math.cos(math.radians(float(a['dec']))); de=float(a['dec'])+float(a['pmdec'] or 0)*dt
    for k,c,o in (('apo','III/286/catalog','APOGEE,Nvis,Jmag,Hmag,Ksmag,Teff,logg,[Fe/H],[M/H],Vsini,HRV'),('tic','IV/39/tic82','TIC,Tmag,Mass,Rad,Teff,UCAC4,2MASS,Kmag')):
        u='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode({'-source':c,'-out':o,'-c':f'{ra:.6f} {de:+.6f}','-c.rs':'3','-out.max':'3'})
        try: t=[l.split('\t') for l in urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research-script'}),timeout=60).read().decode(errors='ignore').splitlines() if l and l[0]!='#']; out[s][k]=[dict(zip([h.strip() for h in t[0]],[z.strip() for z in x])) for x in t[3:]] if len(t)>3 else []
        except Exception as e: out[s][k]=[{'ERR':repr(e)[:60]}]
    print(s,len(out[s]['nb']),out[s]['apo'][:1],out[s]['tic'][:1],flush=True); json.dump(out,open(sys.argv[3],'w')); time.sleep(.5)
print('RESULT tables',len(out))
