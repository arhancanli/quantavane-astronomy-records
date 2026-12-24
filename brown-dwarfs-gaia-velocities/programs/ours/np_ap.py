# cross-match: Gaia DR4 low-mass orbits x APOGEE DR17 stars with 2 or more visits
import numpy as np, csv, json, collections, os
from scipy.spatial import cKDTree
F=lambda x: float(x) if x.strip() not in ('','None','NaN','null') else np.nan
u=lambda a,b: np.c_[np.cos(np.radians(b))*np.cos(np.radians(a)),np.cos(np.radians(b))*np.sin(np.radians(a)),np.sin(np.radians(b))]
ap={}
for l in open('data/rv/ap_star.tsv'):
    a=l.rstrip('\n').split('\t')
    if len(a)<10 or not a[1].strip()[:1].isdigit(): continue
    k=a[0].strip(); n=int(a[4])
    if k not in ap or n>ap[k][3]: ap[k]=(k,F(a[1]),F(a[2]),n,F(a[5]),F(a[6]),F(a[7]),F(a[8]),a[3].strip())
A=list(ap.values()); print('apogee stars',len(A))
tr=cKDTree(u(np.array([a[1] for a in A]),np.array([a[2] for a in A])))
exo={r['source_id']:r for r in csv.DictReader(open('data/exo.csv'))}
pool={}
for f in ('exo_orb.csv','exo_orbs.csv','bd_a.csv','bd_b.csv','bd_c.csv','bd_d.csv','bd_e.csv','bd_f.csv','bd_s.csv'):
    if not os.path.exists('data/'+f): continue
    n=0
    for r in csv.DictReader(open('data/'+f)):
        n+=1
        if r.get('sma','') in ('','NaN') or r['st'] in('SB2','AstroSpectroSB2'): continue
        pool.setdefault((r['source_id'],r['st'],r['period']),{}).update({k:v for k,v in r.items() if v!=''})
    print(f,n,end='; ')
rows=list(pool.values()); print('\npool',len(rows),'stars',len({r['source_id'] for r in rows}))
g=lambda k: np.array([F(r.get(k,'')) for r in rows])
ra,de,pa,pd=g('ra'),g('dec'),np.nan_to_num(g('pmra')),np.nan_to_num(g('pmdec'))
a=ra-pa*17.5/3.6e6/np.cos(np.radians(de)); b=de-pd*17.5/3.6e6
dd,j=tr.query(u(a,b)); sep=np.degrees(dd)*3600
P,e,plx,sma,inc=g('period'),np.nan_to_num(g('eccentricity')),g('plx'),g('sma'),g('inclination')
K=29785*sma/plx*np.sin(np.radians(inc))/(P/365.25*np.sqrt(1-e*e))
out=[]
for i in np.where(sep<2.5)[0]:
    r=rows[i]; x=A[j[i]]; ex=exo.get(r['source_id'],{})
    out.append(dict(sid=r['source_id'],ap=x[0],sep=round(float(sep[i]),2),H=x[7],nv=x[3],vs=x[5],ve=x[6],hrv=x[4],G=F(r['g']),st=r['st'],P=P[i],e=e[i],K=K[i],Kerr=K[i]*F(r.get('smae','nan'))/sma[i],plx=plx[i],inc=inc[i],sig=F(r.get('significance','')),m1=F(r.get('m1','')),m2l=F(r.get('m2_lower',''))*1047.6,m2u=F(r.get('m2_upper',''))*1047.6,pexo=F(r.get('pexo','')),plow=F(r.get('plow','')),cand=ex.get('gaia_candidate_id',''),known=ex.get('known_system',''),origin=ex.get('origin','')))
json.dump(out,open('data/xap.json','w')); S=lambda q: len({o['sid'] for o in q})
print('matched stars',S(out),'exo list',S([o for o in out if o['cand']]),'| nv>=3',S([o for o in out if o['nv']>=3]),'| nv>=3, K>200',S([o for o in out if o['nv']>=3 and o['K']>200]),'| exo nv>=3',S([o for o in out if o['nv']>=3 and o['cand']]))
