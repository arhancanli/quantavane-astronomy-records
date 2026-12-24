# own selection of the heavy mergers from the public catalogue file, and a fresh look at the catalogue on line
import json,urllib.request,os,sys
d=json.load(open('ringdown/data/events_all.json')); B={}
for x in d:
    P={p['name']:p['best'] for p in x['default_parameters']}
    if P.get('final_mass_source') is None and P.get('total_mass_source') is None: continue
    if x['name'] not in B or x['version']>B[x['name']]['v']: B[x['name']]=dict(P,v=x['version'],gps=x['gps'],det=''.join(i[0] for i in x['detectors']),cat=x['catalog'])
L=set(json.load(open('echoes/gw190521/data/events.json')))
print('events with a listed mass',len(B),'latest gps',max(p['gps'] for p in B.values()))
for n,p in sorted(B.items(),key=lambda t:t[1]['gps']):
    mf=p.get('final_mass_source') or 0; mt=p.get('total_mass_source') or 0
    if mf>=95 or mt>=105: print('%-20s %-4s Mf %5.0f Mtot %5.0f far %-9.2e snr %4.1f %-12s %s'%(n,p['det'],mf,mt,p.get('far') or 9,p.get('network_matched_filter_snr') or 0,p['cat'][:12],'USED' if n in L else ''))
