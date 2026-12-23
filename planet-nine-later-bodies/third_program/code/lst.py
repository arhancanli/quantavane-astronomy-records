import json,glob,os
for p in sorted(glob.glob('data/obj/*.json')):
    d=json.load(open(p)); 
    if 'orbit' not in d: print(p,str(d)[:100]); continue
    o=d['orbit']; e={x['name']:x for x in o['elements']}; di=d.get('discovery') or {}
    a=float(e['a']['value']); q=float(e['q']['value'])
    print('%-11s a=%6.0f+-%-6.3g q=%6.2f+-%-6.2g i=%5.1f arc=%-6s nobs=%-4s cc=%s first=%s last=%s | disc %s | %s | des %s'%(d['object']['des'],a,float(e['a']['sigma'] or 0),q,float(e['q']['sigma'] or 0),float(e['i']['value']),o['data_arc'],o['n_obs_used'],o['condition_code'],o['first_obs'],o['last_obs'],di.get('date'),(di.get('location') or di.get('site') or '')[:28],(di.get('who') or '')[:30]))
