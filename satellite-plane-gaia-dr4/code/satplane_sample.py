"""the sample of the rule, repaired: every galaxy with the reason why it is in or out. Writes data/sample_dr3.json, data/membership.csv.
Repair: where the motion adopted by the Local Volume Database is missing from its list of published motions, the adopted value in the main table is used. The first version of this program dropped such galaxies."""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/satplane_sample.py
import csv,json,numpy as np
from collections import Counter
CL=['lmc','smc','sagittarius_1','fornax_1','sculptor_1','leo_1','leo_2','carina_1','sextans_1','draco_1','ursa_minor_1']
LG=['smc','carina_2','carina_3','horologium_1','hydrus_1','phoenix_2','reticulum_2','pictor_2','eridanus_3','ymca_1']     # family of the Large Magellanic Cloud as written in the rule
LOST=['bootes_5','draco_3','bootes_6','leo_minor_1']
r={x['key']:x for x in csv.DictReader(open('data/lvdb_used.csv'))}; D4=json.load(open('data/pm_dr4_delpino.json')); NEW=json.load(open('data/new_galaxies.json')); pm={}
for x in csv.DictReader(open('data/lvdb_pm_used.csv')):
    if x['method']=='GAIA_EDR3' or (x['key'] in('smc','lmc') and x['method']=='HST'): pm.setdefault(x['key'],[]).append(x)
F=lambda s: float(s) if s not in('',None) else np.nan
out=[]; why=[]
for k,x in r.items():
    if x['table'] not in('dwarf_mw','gc_ambiguous'): continue
    P=pm.get(k,[]); pr=None; how=''; ad=x['ref_proper_motion']
    for t in('Battaglia2022','Pace2022','ADOPTED','McConnachie2020'):
        if t=='ADOPTED':
            if not ad: continue
            c=[y for y in P if y['ref_cite']==ad]
            if not c and x['pmra'] and x['table']=='dwarf_mw': c=[dict(ref_cite=ad,pmra_pmdec_corr='',**{q:x[q] for q in('pmra','pmra_em','pmra_ep','pmdec','pmdec_em','pmdec_ep')})]; how='main table'   # the repair
        else: c=[y for y in P if y['ref_cite'].startswith(t)]
        if c: pr=c[0];break
        how=''
    d=dict(key=k,name=x['name'],table=x['table'],gal=x['confirmed_galaxy'],real=x['confirmed_real'],dgc=F(x['distance_gc']),D=F(x['distance']),eD=np.nanmean([F(x['distance_em']),F(x['distance_ep'])]) if x['distance_em'] else np.nan,v=F(x['vlos_systemic']),ev=np.nanmean([F(x['vlos_systemic_em']),F(x['vlos_systemic_ep'])]) if x['vlos_systemic_em'] or x['vlos_systemic_ep'] else np.nan,MV=F(x['M_V']),rh=F(x['rhalf']),ell=F(x['ellipticity']),pa=F(x['position_angle']),ra=F(x['ra']),dec=F(x['dec']),mu0=F(x['distance_modulus']))
    if pr: d.update(pmra=F(pr['pmra']),epmra=(F(pr['pmra_em'])+F(pr['pmra_ep']))/2,pmdec=F(pr['pmdec']),epmdec=(F(pr['pmdec_em'])+F(pr['pmdec_ep']))/2,rho=F(pr['pmra_pmdec_corr']) if pr['pmra_pmdec_corr'] else 0.,ref=pr['ref_cite'])
    else: d.update(pmra=np.nan,ref='none')
    d['grp']='LMCsat' if k in LG else 'classical' if k in CL else 'cluster?' if x['table']=='gc_ambiguous' else 'faint'; out.append(d)
    if x['table']!='dwarf_mw': continue
    has3=d['pmra']==d['pmra']; has4=k in D4 or k in('lmc','sagittarius_1')
    s='in' if has4 else 'in, DR3 step only'
    if d['grp']=='LMCsat': w='out','family of the Large Magellanic Cloud (list of the rule)' if k!='smc' else 'apart: Small Magellanic Cloud, bound to the Large one'
    elif not has3: w='out','no published DR3 motion in the database'
    elif d['dgc']>300: w='out','farther than 300 kpc from the centre'
    elif d['v']!=d['v'] and d['dgc']<=60: w='out','no radial velocity and nearer than 60 kpc'
    else: w=s,('classical' if d['grp']=='classical' else 'faint')+('' if d['v']==d['v'] else ', no radial velocity: 0 +- 120 km/s in the Galactic rest frame')+('' if has4 else '; no published DR4 motion')+('; LOST by the first version of the program' if k in LOST else '')
    why.append(dict(key=k,name=x['name'],group=d['grp'],kpc=round(d['dgc']),dr3=d['ref'] if has3 else '',dr4='yes' if has4 else 'no',rule=w[0],main='yes' if w[0]=='in' and k!='delve_2' else 'no',reason=w[1]+('; in the main sample moved to the family of the Cloud (Vasiliev 2024, Cerny 2026)' if k=='delve_2' else '')))
out.sort(key=lambda d:(d['grp'],d['dgc'])); json.dump(out,open('data/sample_dr3.json','w'),indent=0)
for k in('sagittarius_2','ursa_major_3'): x=r[k]; why.append(dict(key=k,name=x['name'],group='cluster?',kpc=round(F(x['distance_gc'])),dr3='',dr4='yes',rule='out',main='no',reason='may be a star cluster: listed among the clusters in the database'))
for d in NEW: why.append(dict(key=d['key'],name=d['name'],group='faint',kpc=round(d['dgc']) if d['dgc'] else '',dr3='',dr4='yes',rule='out',main='no',reason='announced after the rule was written ('+d['ref']+'); added in the count with new galaxies'))
known={w['key'] for w in why}
for k in D4:
    if k not in known: why.append(dict(key=k,name=r[k]['name'] if k in r else k.replace('_',' '),group='far',kpc=round(F(r[k]['distance_gc'])) if k in r and r[k]['distance_gc'] else '',dr3='',dr4='yes',rule='out',main='no',reason='not a satellite of the Milky Way within 300 kpc'))
w=csv.DictWriter(open('data/membership.csv','w'),list(why[0])); w.writeheader(); w.writerows(why)
m=[x for x in why if x['group'] not in('cluster?','far') and 'announced' not in x['reason']]
print('dwarf galaxies of the Milky Way in the database:',len(m)); print('  no DR3 motion:',[x['key'] for x in m if 'no published DR3' in x['reason']]); print('  other exclusions:',[(x['key'],x['reason'][:40]) for x in m if x['rule']=='out' and 'no published DR3' not in x['reason']])
q=[x for x in m if x['rule']!='out']; print('sample of the rule with DR3:',len(q),Counter(x['group'] for x in q)); print('  lost by the first version:',[x['key'] for x in q if 'LOST' in x['reason']])
q4=[x for x in q if x['rule']=='in']; print('with DR4:',len(q4),Counter(x['group'] for x in q4),'; faint without DR4:',[x['key'] for x in q if x['rule']!='in'])
print('main sample:',Counter(x['group'] for x in q4 if x['main']=='yes')); print('rows of del Pino:',len(D4),'=',Counter(('in' if x['rule']=='in' else x['reason'][:44]) for x in why if x['key'] in D4))
print('RESULT sample',len(out),len(why))
