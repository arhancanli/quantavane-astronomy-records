import json,csv,collections
import numpy as np
C=collections.Counter; f=lambda x: float(x) if x else float('nan')
R=list(csv.DictReader(open('../release/tables/all_265_stars.csv'))); T={}
for S in 'AB':
    for t in json.load(open(f'../data/test_{S}.json')): T.setdefault((S,t['sid']),[]).append(t)
M=collections.defaultdict(list)
for r in csv.DictReader(open('mass_265.csv')): M[r['source_id']].append(r)
o=json.load(open('refit.json')); q=collections.Counter(); ex=[]
from c3_lib import *
vis,el,_,TT=load(); rng=np.random.default_rng(1); low={}
for r in R:
    s=r['gaia_dr4']; t=TT[(r['set'],s)]; e=el[(s,t['st'])]; mu,L=prior(e); X=mu+rng.normal(size=(4000,L.shape[1]))@L.T; X=X[(X[:,0]>0)&(X[:,1]>0)&(X[:,5]>0)]; M1=np.maximum(rng.normal(t['M1'],max(t['M1e'],.1*t['M1']),len(X)),.05); y=(X[:,0]/X[:,1])**3/(X[:,5]/365.25)**2; m=np.full(len(X),.1)
    for _ in range(100): m=(y*(M1+m)**2)**(1/3)
    a,b,c=np.percentile(m*1047.57,[2.5,50,97.5]); low[r['set']+s]=(a,b,c)
    below=[x['combination_method'] for x in M[s] if f(x['m2_lower'])<.08]; ast=[x for x in M[s] if x['combination_method'].startswith(('ORB','ASTRO'))]; astlow=any(f(x['m2_lower'])<.08 for x in ast)
    k=('tested orbit: even the lower 95 limit of the DARK mass is above 80' if a>80 else 'lower limit below 80, middle above 80' if b>80 else 'middle below 80'); q[(k,'Gaia below-80 row: astrometric' if astlow else 'only '+'/'.join(sorted(set(below))) if below else 'none')]+=1
    r['k']=k; r['astlow']=astlow
for k,v in sorted(q.items()): print(k,v)
for k in ('tested orbit: even the lower 95 limit of the DARK mass is above 80','lower limit below 80, middle above 80','middle below 80'):
    z=[r for r in R if r['k']==k]; print(k[:44],len(z),'contradicted',sum(r['contradicted']=='yes' for r in z),'passes',sum(r['result_first_run']=='passes' for r in z),'undecided',sum(r['result_first_run']=='undecided' for r in z),'by reason',dict(C(r['result_first_run'] for r in z if r['contradicted'])))
for a in (True,False):
    z=[r for r in R if r['astlow']==a]; print('astrometric low row',a,len(z),'contradicted',sum(r['contradicted']=='yes' for r in z),'passes',sum(r['result_first_run']=='passes' for r in z))
json.dump(low,open('low.json','w'))
for s in ('638650611734549760',): print([ (x['combination_method'],x['m1'],x['m2'],x['m2_lower'],x['m2_upper']) for x in M[s]])
sh=[('A','ASOI-00054'),('A','ASOI-07920'),('A','ASOI-02359'),('A','BDASOI-00150'),('B','BDASOI-01920')]; K={r['gaia_candidate_id'][5:]:r['source_id'] for r in csv.DictReader(open('k1a0_265.csv'))}; K.update({r['gaia_planet_list'][5:]:r['gaia_dr4'] for r in R if r['gaia_planet_list']})
for S,n in sh:
    s=K[n]; t=TT.get((S,s)) or TT.get(('B',s)) or TT.get(('A',s)); v,jd,e,V=good(vis,t['ap']); x=o.get('A'+s) or o['B'+s]; m=rv(np.array(x['x']),jd)[0]*x['sg']; m-=((m-V)/e**2).sum()/(1/e**2).sum()
    print(n,s,t['ap'],t['st'],'G%.1f P%.0f e%.2f M1 %.2f sig %.0f'%(t['G'],t['P'],t['e'],t['M1'],t['sig']),'dark mass %.0f (%.0f-%.0f)'%(low.get('A'+s,low.get('B'+s))[1],*[low.get('A'+s,low.get('B'+s))[i] for i in(0,2)]))
    print('   ',' '.join('%d:%.2f(%.2f|%.2f)w%s'%(a-2450000,b,c,d,q['fwhm']) for a,b,c,d,q in list(zip(jd,V,e,m,v))[:28]))
