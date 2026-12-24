import json,csv,collections
C=collections.Counter; f=lambda x: float(x) if x else float('nan')
o=json.load(open('refit.json')); low=json.load(open('low.json')); R=list(csv.DictReader(open('../release/tables/all_265_stars.csv'))); main={r['gaia']:r for r in csv.DictReader(open('../release/tables/main_table.csv'))}
K={r['source_id']:r for r in csv.DictReader(open('k1a0_265.csv'))}; M=collections.defaultdict(list)
for r in csv.DictReader(open('mass_265.csv')): M[r['source_id']].append(r)
asoi={x['sid']:x['cand'] for S in 'AB' for x in json.load(open(f'../data/test_{S}.json')) if x['cand']}
K21=set()
for l in open('../data/rv/k21_table1.tsv'):
    a=[x.strip() for x in l.split('\t')]
    if len(a)>5 and a[1].startswith('2M'): K21.add(a[1])
w=csv.writer(open('reclass_265.csv','w')); w.writerow('gaia_dr4 apogee_id paper_verdict group astrometric_row_below_80 dark_mass_low95 dark_mass_mid dark_mass_high95 visits epochs chi2_dark chi2_still chi2_free p_dark_orbit f_free sf_free safe reason double_line_list'.split())
T=collections.defaultdict(C); TS=collections.defaultdict(C); unsafe=[]; kin=C()
for r in R:
    s=r['gaia_dr4']; k=r['set']+s; x=o[k]; ast=any(m['combination_method'].startswith(('ORB','ASTRO')) and f(m['m2_lower'])<.08 for m in M[s]); gid=K.get(s,{}).get('gaia_candidate_id','')
    grp='BDASOI' if 'BDASOI' in gid else 'planet list' if (asoi.get(s) or 'ASOI' in gid) else 'rest, astrometric row below 80' if ast else 'no astrometric row below 80'
    if grp in('BDASOI','planet list') and not ast: grp+=' (row above 80)'
    v='contradicted' if r['contradicted'] else r['result_first_run']; safe=''; why=''
    if r['contradicted']:
        c=r['result_first_run']; weak=[]
        if c=='double' and x['p1']>1e-3: weak.append('double lines in %d of %d visits, velocities fit a dark orbit'%(x['nc2'],x['n']))
        elif c=='no motion':
            if x['c1']-x['cf']<10 or x.get('jit',9)<=.2: weak.append('0.2 km/s extra scatter removes it')
        elif c!='twin':
            if x['p1']>1e-3: weak.append('a dark orbit fits (p %.0e)'%x['p1'])
            if x.get('pdrop',0)>1e-3: weak.append('hangs on one visit')
            if x.get('jit',9)<=.2: weak.append('0.2 km/s extra scatter removes it')
        safe='no' if weak else 'yes'; why='; '.join(weak); kin[(c,safe)]+=1
        if weak: unsafe.append((r['apogee_id'],c,grp,gid or asoi.get(s,''),why))
        v+=' safe' if safe=='yes' else ' weak'
    T[grp][v]+=1; T[grp]['N']+=1; T[grp]['in table']+=s in main; T[grp]['K21']+=bool(r['contradicted']) and r['apogee_id'] in K21
    w.writerow([s,r['apogee_id'],r['result_first_run'],gid or asoi.get(s,'') or grp,ast,*['%.0f'%z for z in low[k]],x['n'],x['ep'],'%.1f'%x['c1'],'%.1f'%x['c0'],'%.1f'%x['cf'],'%.1e'%x['p1'],'%.2f'%x['ff'],'%.2f'%x['sff'],safe,why,r['apogee_id'] in K21])
for k,v in sorted(T.items()): print(k,dict(v))
print(kin); print(len(unsafe)); [print('  ',*u) for u in unsafe]
a=[r for r in R if any(m['combination_method'].startswith(('ORB','ASTRO')) and f(m['m2_lower'])<.08 for m in M[r['gaia_dr4']])]; print('honest sample',len(a),C('contradicted' if r['contradicted'] else r['result_first_run'] for r in a),'Gaia upper limit above 80 (twin allowed) in',sum(max([f(m['m2_upper']) for m in M[r['gaia_dr4']] if m['m2_upper']]+[0])>.08 for r in a))
print('passes not in table',sum(r['result_first_run']=='passes' and r['gaia_dr4'] not in main for r in R),'table stars first run',C(r['result_first_run'] for r in R if r['gaia_dr4'] in main)); print('passes outside table: dark mass',sorted(int(f(r['mass_if_dark_mjup'])) for r in R if r['result_first_run']=='passes' and r['gaia_dr4'] not in main))
