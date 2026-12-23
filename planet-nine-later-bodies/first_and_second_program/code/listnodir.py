import json
j=json.load(open('data/sbdb_tno_20261223.json')); print(j['signature'],j['count'],len(j['data'])); f=j['fields']; R=[dict(zip(f,r)) for r in j['data']]
fl=lambda x: float(x) if x not in (None,'') else float('nan')
print('a>150:',sum(fl(r['a'])>150 for r in R),'and q>42:',sum(fl(r['a'])>150 and fl(r['q'])>42 for r in R), max(r['last_obs'] for r in R if r['last_obs']))
S=[r for r in R if fl(r['a'])>140 and fl(r['q'])>38]
S.sort(key=lambda r:r['full_name'].strip())
for r in S: print(r['full_name'].strip()[-30:].ljust(30),'a=%.0f q=%.1f H=%s cc=%s arc=%s n=%s first=%s last=%s sa=%s ep=%s'%(fl(r['a']),fl(r['q']),r['H'],r['condition_code'],r['data_arc'],r['n_obs_used'],r['first_obs'],r['last_obs'],str(r['sigma_a'])[:6],r['epoch']))
