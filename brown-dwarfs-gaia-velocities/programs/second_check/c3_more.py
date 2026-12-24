import sys,csv,io,json,collections,glob,os; sys.path.insert(0,'PATH_TO_TAP_HELPER')
from tapr import q
C=collections.Counter
five={'834923367257321856':'HD 91347','31251045334952960':'HD 19518','1935133906477014016':'HD 218868','4879850208590379904':'HIP 22907','4258375617747092864':'HIP 92200'}
b=','.join(five)
for sql in (f"select source_id,solution_type,subtype,period,period_error,significance,gof,efficiency,flags,semi_major_axis,semi_major_axis_error,inclination,parallax from gaiadr4.nss_two_body_orbit where source_id in ({b})",f"select source_id,solution_origin,gaia_candidate_id,strict_sample,gold_sample,periodogram_log10fap,reduced_chi2_with_jitter,scanangle_ampl_h3,p_dark,m2_dark from gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 where source_id in ({b})"):
    r=q(sql,50,3,90)
    for x in csv.DictReader(io.StringIO(r)): print(five.get(x['source_id']),{k:(v[:9] if k!='solution_type' else v) for k,v in x.items() if v and k!='source_id'})
R=list(csv.DictReader(open('../release/tables/all_265_stars.csv'))); o=json.load(open('refit.json'))
print('type of tested orbit',C((o[r['set']+r['gaia_dr4']]['st'],'contra' if r['contradicted'] else r['result_first_run']) for r in R))
K=set(); L=set()
for i,l in enumerate(open('../data/rv/k21_table1.tsv')):
    a=l.split('\t'); 
    if a[0].startswith('2M'): (K if a[1].strip()=='2' else L).add(a[0].strip())
k21=lambda a: a in K or a in L
print('Kounkel stars',len(K),len(L),'| 93 in Kounkel:',sum(k21(r['apogee_id']) for r in R if r['contradicted']),C(r['result_first_run'] for r in R if r['contradicted'] and k21(r['apogee_id'])),'others in Kounkel',C(r['result_first_run'] for r in R if not r['contradicted'] and k21(r['apogee_id'])))
hdr=[l for l in open('../data/rv/k21_table1.tsv') if not l.startswith('#')][:4]; print([h[:90] for h in hdr])
print([ (f,os.path.getsize(f)) for f in glob.glob('../data/riv/vg/**',recursive=True) if os.path.isfile(f)][:14])
ids={r['gaia_dr4']:r for r in R}; hit=collections.defaultdict(set)
for f in glob.glob('../data/riv/vg/**/*.csv',recursive=True):
    for x in csv.DictReader(open(f,errors='ignore')):
        for k,v in x.items():
            if v in ids: hit[v].add((os.path.basename(f),str({a:c for a,c in x.items() if a and any(w in a.lower() for w in('verdict','class','status','outcome'))})[:120]))
print('VG has',len(hit),'of 265; contradicted among them',sum(ids[s]['contradicted']=='yes' for s in hit))
for s in hit:
    if ids[s]['contradicted']: print(s[-7:],ids[s]['result_first_run'],list(hit[s])[:2])
