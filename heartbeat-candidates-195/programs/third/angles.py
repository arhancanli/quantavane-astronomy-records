"""the angle the light asks for against Gaia's angle, for every star whose pulse passes everything EXCEPT the direction (z>2): a flat part = signals that are real but not tides (or wrong angles)"""
import json,csv,numpy as np,collections
H='./'; Q={r['source_id']:r for r in csv.DictReader(open(H+'data/ranked.csv'))}; rc={r['id']:r for r in csv.DictReader(open(H+'check/out/recount.csv'))}
def best(r,zmin=2):
    b=None
    for f in 'ps':
        p=r.get(f)
        if not p: continue
        z=p['F']/max(p['rmax'],1e-6); ok=p['nab']==0 and (abs(p['dph'])<=p['win']+.5*p['wid'] or p['F']>=.9*p['Fall']) and p['S']>0 and p['s2i'] is not None and p['s2i']<1.15 and p['npas']>=2 and z>zmin
        if ok and (b is None or z>b['z']): b=dict(p,z=z,f=f)
    return b
X=[]
for l in open(H+'results/full/results.jsonl'):
    r=json.loads(l); b=best(r)
    if b: X.append((r['id'],b['dw'],b['z'],float(Q[r['id']]['w_e']),float(Q[r['id']]['e']),r['id'] in rc,b['f'],b['s2i'],b['P'],b['T0']))
d=np.array([x[1] for x in X]); z=np.array([x[2] for x in X]); we=np.array([x[3] for x in X]); s=np.array([x[7] for x in X])
print('pass all but the direction, z>2:',len(X),'in 399:',sum(x[5] for x in X))
B=np.arange(-90,91,15); 
for nm,m in (('all',z>2),('z 2-3',(z>2)&(z<3)),('z 3-5',(z>=3)&(z<5)),('z 5-20',(z>=5)&(z<20)),('z>20',z>=20),('w_e<5',we<5)): print('%-7s'%nm,np.histogram(d[m],B)[0], 'flat part per 60 deg from |dw|>45:',round((np.abs(d[m])>45).sum()/90*60,1),'inside 30:',(np.abs(d[m])<=30).sum())
json.dump([x for x in X if not x[5]],open(H+'check/out/wrongdir.json','w'))
import os; print('curves on disk of the wrong-direction ones',sum(os.path.exists(H+'search/data/lc/%s.npz'%x[0]) for x in X if not x[5]),'of',sum(not x[5] for x in X))
