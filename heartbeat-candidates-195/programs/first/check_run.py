"""search step 1+2: check of the cloud run and the PUBLISHED rule (paper: z>2 and direction) applied unchanged. -> out/verdicts.csv"""
import sys,json,csv,os,collections,numpy as np
H=os.path.expanduser('./'); sys.path.insert(0,H+'code'); import summary as S
L=list(csv.DictReader(open(H+'cloud/hb-full/dataset/ranked_full.csv'))); K=list(csv.DictReader(open(H+'data/ranked.csv'))); Q={r['source_id']:r for r in K}; S.Q.update(Q)
raw=open(H+'results/full/results.jsonl').read().splitlines(); R=[json.loads(l) for l in raw]; ids=[r['id'] for r in R]; ord_={r['source_id']:i for i,r in enumerate(L)}
print('ranked list',len(K),'cloud list',len(L),'in ranked',sum(r['source_id'] in Q for r in L),'same rows',sum(Q[r['source_id']]==r for r in L if r['source_id'] in Q))
print('rows',len(R),'distinct',len(set(ids)),'not in list',sum(i not in ord_ for i in ids),'last index',max(ord_[i] for i in ids),'missing in first 8400:',[r['source_id'] for r in L[:8400] if r['source_id'] not in set(ids)][:9])
nod=[r for r in R if r.get('none')]; half=[r for r in R if not r.get('none') and (not r.get('p') and not r.get('s'))]; err=[r for r in R if 'ERR' in r.get('prov','')]; print('no data',len(nod),'too few points',len(half),'download errors in prov',len(err), 'of them all sectors',sum(all('ERR' in x for x in r['prov'].split()) for r in err))
f=float
sel=lambda q: f(q['S_ppm'])>400 and f(q['fill_peri'])<.45 and f(q['dphi'])<.05 and f(q['sig'])>12 and f(q['K'])>8
old=[json.loads(l) for l in open(H+'results/new.jsonl')]; O={r['id']:r for r in old}; N={r['id']:r for r in R}
def cl(r,z=2.):
    v=S.verdict(r)
    if v is None: return None
    return 'pass' if v['ok'] and v['wok'] and v['z']>z else 'loose' if v['ok'] and v['wok'] else 'pulse' if v['ok'] else 'none'
co=[i for i in O if i in N]; T=collections.Counter((cl(O[i]),cl(N[i])) for i in co); print('first 230 also in the cloud run',len(co),'missing',[i for i in O if i not in N][:5]); print('first -> cloud',dict(T)); 
same=sum(O[i].get('prov')==N[i].get('prov') for i in co); print('same sectors',same,'identical F',sum((O[i].get('p') or {}).get('F')==(N[i].get('p') or {}).get('F') for i in co)); print('changed:',[(i,cl(O[i]),cl(N[i]),O[i].get('prov'),N[i].get('prov')) for i in co if (cl(O[i])=='pass')!=(cl(N[i])=='pass')])
V=[]
for r in R:
    q=Q[r['id']]; v=S.verdict(r); c=cl(r); V.append(dict(id=r['id'],tic=r.get('tic',''),rank=ord_[r['id']],first230=int(r['id'] in O),sel=int(sel(q)),cls=c or 'nodata',G=r['G'],P=r['P'],e=r['e'],w=round(r['w'],2),S_pred=r['S_pred'],prov=r.get('prov',''),ns=r.get('ns',''),**({k:v[k] for k in ('nm','z','F','S','s2i','dw','dph','win','wid','rms','npas','T0','beam')} if v else {})))
    if v: V[-1]['Plc']=v['P']; V[-1]['P']=r['P']
ks=[]; [ks.append(k) for v in V for k in v if k not in ks]; w=csv.DictWriter(open('out/verdicts.csv','w'),ks); w.writeheader(); w.writerows(V)
D=[v for v in V if v['cls']!='nodata']; print('with data',len(D),dict(collections.Counter(v['cls'] for v in V)))
for nm,g in (('inside published selection cuts',lambda v:v['sel']),('outside',lambda v:not v['sel'])): 
    d=[v for v in V if g(v)]; print(nm,len(d),'data',sum(v['cls']!='nodata' for v in d),dict(collections.Counter(v['cls'] for v in d)),'not in first 230:',dict(collections.Counter(v['cls'] for v in d if not v['first230'])))
allsel=[r for r in L if sel(r)]; print('selection cuts in the whole list',len(allsel),'reached by the run',sum(r['source_id'] in N for r in allsel),'of', len([r for r in K if sel(r) and not r['known']]))
hi=[v for v in V if v.get('z') and v['cls'] in('pass','loose','pulse') and v['s2i']>.25]; print('pulse, sin2i>.25:',len(hi),'direction within 30:',sum(abs(v['dw'])<30 for v in hi))
lc=set(x[:-4] for x in os.listdir(H+'results/full/data/lc')); print('lc files',len(lc),'ok stars',sum(v['cls'] in('pass','loose','pulse') for v in V),'match',lc=={v['id'] for v in V if v['cls'] in('pass','loose','pulse')})
b=np.array([v['S_pred'] for v in D]); print('S_pred range of run',b.min(),b.max()); print('known column filled in cloud list',sum(bool(r['known']) for r in L))
