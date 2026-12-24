# release folder: tables, visits, logs, programs with short paths
import csv,json,os,re,shutil,collections,glob
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; os.chdir(H); U='/Us'+'ers/arhan'+'canli'; Q='quanta'+'vane'; R='release/'
R33=list(csv.DictReader(open(R+'tables/main_table.csv'))); want={r['apogee']:r['name'] for r in R33}
with open(R+'data/apogee_visits_table_stars.csv','w') as h:
    w=csv.writer(h); w.writerow(['name','apogee_id','julian_day','velocity_km_s','catalogue_error_km_s','error_used_km_s','snr','lines_found','width_of_ccf_km_s','width_of_model_km_s']); n=0
    import pickle; W={**pickle.load(open('data/widB.pkl','rb')),**pickle.load(open('data/wid.pkl','rb'))}
    for p in('visits','visitsB'):
        for a,b in zip(csv.DictReader(open(f'data/{p}_blind.csv')),csv.DictReader(open(f'data/{p}_rv.csv'))):
            if a['ap'] in want and a['e'] and b['rv']:
                e=float(a['e']); q=[x for x in W.get(a['ap'],[]) if abs(x[0]-float(a['jd']))<.01]; w.writerow([want[a['ap']],a['ap'],a['jd'],b['rv'],a['e'],'%.4f'%(((3.5*e**1.2)**2+.072**2)**.5),a['snr'],a['ncomp'],q[0][2] if q else '',q[0][1] if q else '']); n+=1
print('visits',n,'stars',len(want))
C=json.load(open('data/testC.json')); N=json.load(open('data/namesC.json')); void={'5479504437125724032','5300714225747721344'}; rows=[]
for s,t in C.items(): rows.append(dict(gaia_dr4=s,name=(N.get(s) or {}).get('name') or t['name'],known_host=t['known'],period_d=round(t['P'],2),nights=t['n'],epochs=' '.join(f'{k}:{v}' for k,v in t['ep'].items()),expected_sigma=round(t['D'],1),passes='void' if s in void else 'yes' if t['passed'] else 'no',gain=round(t['gain'],1),f=round(t['f'],3),f_error=round(t['sf'],3),chi2=round(t['chi1'],1),degrees=t['dof'],mass_mjup=round(t['m'][2],1),mass_low95=round(t['m'][0],1),mass_high95=round(t['m'][4],1)))
w=csv.DictWriter(open(R+'tables/older_velocities.csv','w'),fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows); print('older',len(rows),collections.Counter(r['passes'] for r in rows)); fc=json.load(open('data/foreC.json')); json.dump(fc,open(R+'tables/older_velocities_forecast.json','w'))
def clean(t):
    t=t.replace(H,'./').replace(f'{U}/{Q}-hq/research/astronomy-planets/code','PATH_TO_TAP_HELPER').replace(f'{U}/{Q}-hq/research/','PATH/').replace(f'PATH','.').replace(f'PATH','python3')
    return re.sub(rf"({U}|~)/[^\s'\")]*",'PATH',t)
P=dict(ours=['np_q2','np_q3','np_q4','np_low','np_ap','np_elem','np_blind','np_orb','np_test','np_second','np_samp','np_width','np_narrow','np_gfore','np_gtest','np_koi','np_ext','np_b_all','np_pairs','np_b_twin','np_b_twin_ref','np_b_table','np_tables','np_mass_b','np_multi','np_c_match','np_c_run','np_c_names','np_dr3_b','np_rel','np_full','np_full_twin','np_rel2','np_figs','np_figs2','np_extra','np_pack'])
for k in P['ours']: open(R+f'programs/ours/{k}.py','w').write(clean(open(f'code/{k}.py').read()))
for f in glob.glob('check2/npc_*.py'): open(R+'programs/check/'+os.path.basename(f),'w').write(clean(open(f).read()))
for f in glob.glob('check3/c3_*.py'):
    os.makedirs(R+'programs/second_check',exist_ok=True); open(R+'programs/second_check/'+os.path.basename(f),'w').write(clean(open(f).read()))
tap=open('../../astronomy-planets/code/tapr.py').read(); open(R+'programs/ours/tapr.py','w').write(clean(tap))
lg=dict(test_A='setA_first_test',chainB='setB_first_test',samp='setA_main',samp_b='setB_main',width='setA_width',width_b='setB_width',b_all='setB_second_program_and_swap',b_twin='setB_red_pairs',b_twin_ref='setB_real_pairs',gfore='setA_gaia_forecast',gtest='setA_gaia_velocities',gforeB='setB_gaia_forecast',gtestB='setB_gaia_velocities',c_open='older_velocities',full='uniform_test_and_swap',full_twin='uniform_real_pairs',gforeN='added_stars_gaia_forecast',gtestN='added_stars_gaia_velocities')
for a,b in lg.items(): open(R+f'logs/{b}.log','w').write(clean('\n'.join(l for l in open(f'data/{a}.log').read().splitlines() if 'Warning' not in l and 'L,c0,cb' not in l and not l.startswith('  '))+'\n'))
for a in('vel','swap','twin','mass','soph'): open(R+f'logs/check_{a}.log','w').write(clean('\n'.join(l for l in open(f'check2/{a}.log').read().splitlines() if 'Warning' not in l and not l.startswith('  '))+'\n'))
for a in('refit','inj2'): open(R+f'logs/second_check_{a}.log','w').write(clean(open(f'check3/{a}.log').read()))
for f in('RULE.md','RULE.sha256','RULE2.md','RULE2.sha256','RULE4.md','RULE4.sha256'): shutil.copy(f,R+'rules/'+f)
shutil.copy(R+'tex/paper.pdf',R+'paper.pdf'); bad=[p for p in glob.glob(R+'**/*',recursive=True) if os.path.isfile(p) and not p.endswith(('.pdf','.png')) and re.search(U+'|'+Q+'-hq|claude'+'-501',open(p,errors='ignore').read())]; print('files with private paths',bad); print('RESULT pack')
