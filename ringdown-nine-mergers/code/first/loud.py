import json
a=json.load(open('data/events_all.json')); g=[e for e in a if e['catalog'] in('GWTC-1-confident','GWTC-2.1-confident','GWTC-3-confident','GWTC-4.0','GWTC-4.1','GWTC-5.0','GWTC-6.0')]
best={}
for e in g:
    b=e['shortName'].rsplit('-v',1)[0]
    if b not in best or e['version']>best[b]['version']: best[b]=e
def p(e,k):
    for q in e['default_parameters']:
        if q['name']==k: return q['best']
rows=[]
for b,e in best.items(): rows.append((p(e,'network_matched_filter_snr') or 0,b,e['catalog'],e['gps'],e['detectors'],p(e,'final_mass_source'),p(e,'redshift'),p(e,'final_spin'),p(e,'mass_1_source'),p(e,'mass_2_source'),p(e,'far')))
rows.sort(key=lambda r:-r[0]); json.dump(rows,open('data/loud.json','w'))
print(len(rows)); print([q['name'] for q in g[-1]['default_parameters']]); print([q['name'] for q in best['GW150914']['default_parameters']])
for r in rows[:46]: print(*r)
