"""program 1: table of poles for every galaxy with a DR4 motion, with the lists of the family. Writes data/table_satellites.csv and data/table_program1.csv."""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/satplane_table.py
from satplane_model import *
import csv
rng=np.random.default_rng(3); t=json.load(open('data/pm_dr4_delpino.json')); N=json.load(open('data/new_galaxies.json')); mem={x['key']:x for x in csv.DictReader(open('data/membership.csv'))}
D4={k:(v['pmra'],v['pmdec'],v['e1'],v['e2'],v['rho'],v['N'],'del Pino 2026') for k,v in t.items()}; D4['lmc']=(1.843,.347,.006,.015,0.,'','Gaia Collaboration 2026'); D4['sagittarius_1']=(-2.679,-1.394,.003,.003,0.,'','An 2024 (no DR4 value)')
for d in N: D4[d['key']]=(d['pmra4'],d['pmdec4'],d['e1'],d['e2'],0.,'',d['ref'].split(',')[0]); S.append(dict(d,vprior=False,pmra=np.nan))
ex=json.load(open('data/lists_extra.json')); nm=lambda d: d['name'].replace('ö','o')
R6=['carina_2','carina_3','horologium_1','hydrus_1','phoenix_2','reticulum_2']; isin=lambda d,L: any(nm(d)==x or nm(d)==x+' I' for x in L)
rows=[]
for d in S:
    k=d['key']
    if k not in D4 or d['grp'] not in('classical','faint','LMCsat') or k=='smc' or (d['dgc'] or 60)>300: continue
    m=D4[k]; p,D,v=draw(rng,d,m[:2],cov(*m[2:5]),8000); X,V=gal(d['ra'],d['dec'],D,p[:,0],p[:,1],v); Q=poles(X,V); vt,_=vtan(X,V); w=np.exp(-vt**2/2/140**2); w/=w.sum(); c=Q@n0; a=(Q*w[:,None]).sum(0); a/=np.linalg.norm(a); l,b=lb(a); x0=X.mean(0); s=np.sqrt(max(1-(x0/np.linalg.norm(x0)@n0)**2,0)); h=d['pmra']==d['pmra']; rg=np.linalg.norm(gal(d['ra'],d['dec'],d['D'],np.zeros(1),np.zeros(1),np.zeros(1))[0])
    rows.append(dict(galaxy=k,name=d['name'],group={'LMCsat':'cloud'}.get(d['grp'],d['grp']),ra=d['ra'],dec=d['dec'],distance_kpc=d['D'],e_distance=round(d['eD'],2),distance_centre_kpc=round(rg,1),vlos=round(d['v'],1),e_vlos=round(d['ev'],1) if d['ev']==d['ev'] else 2.,vlos_assumed=int(bool(d.get('vprior'))),
      pmra_dr3=d['pmra'] if h else '',e_pmra_dr3=round(d['epmra'],4) if h else '',pmdec_dr3=d['pmdec'] if h else '',e_pmdec_dr3=round(d['epmdec'],4) if h else '',corr_dr3=d['rho'] if h else '',source_dr3=d['ref'] if h else '',pmra_dr4=m[0],e_pmra_dr4=m[2],pmdec_dr4=m[1],e_pmdec_dr4=m[3],corr_dr4=m[4],member_stars=m[5],source_dr4=m[6],
      l_pole=round(float(l[0]),1),b_pole=round(float(b[0]),1),spread_pole=round(float(np.degrees(np.sqrt((w*np.arccos(np.clip(Q@a,-1,1))**2).sum()))),1),angle_to_normal=round(float(np.degrees(np.arccos(np.clip(a@n0,-1,1)))),1),in_plane=round(float(w[c>=.8].sum()),3),in_opposite=round(float(w[c<=-.8].sum()),3),by_chance=round(coneprob(s),3),
      main_sample=int(d['grp']=='classical' or mem.get(k,{}).get('main')=='yes'),in_rule=int(mem.get(k,{}).get('rule')=='in'),new_after_rule=int(d['name'] in[x['name'] for x in N]),
      cloud_kallivayalil18_patel20=int(k in R6[:4]),cloud_rule_erkal20=int(k in R6),cloud_vasiliev24_present=int(k in R6 or k=='delve_2'),cloud_battaglia22=int(isin(d,ex['lists']['Battaglia 2022 likely + possible + captured (8)'])),cloud_vasiliev24_past=int(isin(d,ex['lists']['Vasiliev 2024 present + past P>0.2 (13)'])),prob_cloud_vasiliev24=next((v_ for n_,v_ in ex['prob_vas'].items() if n_==nm(d)),''),prob_cloud_own_orbits=next((v_ for n_,v_ in ex['prob'].items() if n_ in(nm(d),nm(d)[:-2])),'')))
rows.sort(key=lambda r:(r['new_after_rule'],r['group'],r['distance_centre_kpc']))
for f in('data/table_satellites.csv','data/table_program1.csv'): w=csv.DictWriter(open(f,'w'),list(rows[0])); w.writeheader(); w.writerows(rows)
g=lambda q,c: sum(r[c] for r in rows if q(r)); main=lambda r: r['main_sample'] and r['group']=='faint'
print('rows',len(rows),'| main faint',sum(1 for r in rows if main(r)),'+cone %.2f chance %.2f'%(g(main,'in_plane'),g(main,'by_chance')),'| classical +cone %.2f chance %.2f'%(g(lambda r:r['group']=='classical','in_plane'),g(lambda r:r['group']=='classical','by_chance'))); print('RESULT table',len(rows))
