import json,csv,collections,math
import numpy as np
C=collections.Counter; f=lambda x: float(x) if x else float('nan')
o=json.load(open('refit.json')); R=list(csv.DictReader(open('../release/tables/all_265_stars.csv')))
K={r['source_id']:r for r in csv.DictReader(open('k1a0_265.csv'))}
asoi={x['sid']:x['cand'] for S in 'AB' for x in json.load(open(f'../data/test_{S}.json')) if x['cand']}
def reason(x):
    fits=x['p1']>1e-3
    if fits: return 'A dark orbit fits after all'
    if x.get('pdrop',0)>1e-3 and x['n']>=5: return 'B fits when one visit is dropped'
    if x.get('jit',9)<=.2: return 'C fits with 0.1-0.2 km/s extra jitter'
    if x['pf']>1e-3 and x['ff']<.5 : return 'D moves too little or not'
    if x['pf']>1e-3 and x['ff']>1.2: return 'E moves too much, Gaia curve shape fits'
    if x['nc2']>=2 or (x['nc2'] and x['n']<5): return 'F two line systems, no single curve'
    return 'G no curve of this orbit fits (third body, blend, wrong period)'
T=collections.defaultdict(C); det=[]
for r in R:
    x=o[r['set']+r['gaia_dr4']]; x['why']=reason(x); s=r['gaia_dr4']; k=K.get(s,{}); x['cls']=(k.get('gaia_candidate_id') or asoi.get(s,''))
    if r['contradicted']: T[r['result_first_run']][x['why']]+=1; det.append((r,x))
for k,v in T.items(): print(k,sum(v.values()),dict(sorted(v.items())))
print('all',sorted(C(x['why'] for r,x in det).items())); print('giants logg<3.5 among 93',sum(x['logg']<3.5 for r,x in det),'of all',sum(x['logg']<3.5 for x in o.values()))
print('no motion at all (p0>1e-3) among 93:',sum(x['p0']>1e-3 for r,x in det),'epochs<=2',sum(x['ep']<=2 for r,x in det),'epochs 1',sum(x['ep']==1 for r,x in det),'mass if dark >80',sum(f(r['mass_if_dark_mjup'])>80 for r,x in det),'>120',sum(f(r['mass_if_dark_mjup'])>120 for r,x in det))
print('passes >80:',sum(f(r['mass_if_dark_mjup'])>80 for r in R if r['result_first_run']=='passes'),'all >80:',sum(f(r['mass_if_dark_mjup'])>80 for r in R),'all >120',sum(f(r['mass_if_dark_mjup'])>120 for r in R))
print('passing stars that fail my fit:',[(k[-6:],'%.1e'%o[k]['p1']) for r in R for k in [r['set']+r['gaia_dr4']] if r['result_first_run']=='passes' and o[k]['p1']<1e-3]); print('undecided that fail my fit',sum(o[r['set']+r['gaia_dr4']]['p1']<1e-3 for r in R if r['result_first_run']=='undecided'))
for r,x in det:
    if x['why'][0] in 'ABCD' or r['result_first_run'] in('no motion','twin','wrong curve') or x['cls']: print(r['gaia_dr4'][-6:],r['result_first_run'][:7],x['why'][:1],'n%d ep%d'%(x['n'],x['ep']),'D%.1f sig%.0f'%(x['D'],x['sig']),'c0 %.0f c1 %.0f(yy %.0f) cf %.0f'%(x['c0'],x['c1'],x['yy'],x['cf']),'f%.2f+-%.2f'%(x['ff'],x['sff']),'lane c1draw %.0f'%x['qdraw'],'p1 %.0e pd %.0e'%(x['p1'],x.get('pdrop',0)),'jit',x.get('jit','-'),'2l%d'%x['nc2'],'lg%.1f'%x['logg'],'P%.0f'%x['P'],'rms%.2f'%x['rms'],'m',r['mass_if_dark_mjup'],x['cls'][5:])
