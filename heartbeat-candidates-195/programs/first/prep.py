"""TIC number and TESS light-curve files for many stars at once. usage: prep.py LIST.csv  -> data/products.json {source_id:[tic,{sector:{prov:url}}]}"""
import sys,os,json,csv,time; sys.path.insert(0,os.path.expanduser('./code')); import vpt_tess as V
import numpy as np
fn='data/products.json'; D=json.load(open(fn)) if os.path.exists(fn) else {}; L=[r for r in csv.DictReader(open(sys.argv[1])) if r['source_id'] not in D]; t0=time.time(); T={}
import concurrent.futures as cf
tf='data/tic.json'; T=json.load(open(tf)) if os.path.exists(tf) else {}
def cone(x):
    r=V.mast('Mast.Catalogs.Tic.Cone',dict(ra=float(x['ra']),dec=float(x['dec']),radius=.003)); r=[z for z in r if z.get('Tmag') and abs(z['Tmag']-float(x['G']))<1.5]; return x['source_id'],(str(min(r,key=lambda z:z.get('dstArcSec',9e9))['ID']) if r else None)
with cf.ThreadPoolExecutor(2) as ex:
    for j in cf.as_completed([ex.submit(cone,x) for x in L if x['source_id'] not in T]):
        try: k,v=j.result()
        except Exception as e: print('ERR',repr(e)[:60]); continue
        if v: T[k]=v
        if len(T)%20==0: json.dump(T,open(tf,'w'))
json.dump(T,open(tf,'w')); T={k:v for k,v in T.items() if k in {x['source_id'] for x in L}}
print('after cone',len(T),round(time.time()-t0),flush=True); inv={v:k for k,v in T.items()}; ids=list(inv)
for a in range(0,len(ids),20):
    b=ids[a:a+20]
    try: R=V.mast('Mast.Caom.Filtered',dict(columns='target_name,provenance_name,sequence_number,dataURL',filters=[dict(paramName='target_name',values=b),dict(paramName='dataproduct_type',values=['timeseries']),dict(paramName='obs_collection',values=['HLSP','TESS']),dict(paramName='provenance_name',values=['QLP','TESS-SPOC','SPOC'])]))
    except Exception as e: print('ERR',a,repr(e)[:80],flush=True); continue
    for i in b: D[inv[i]]=[i,{}]
    for r in R:
        u=r.get('dataURL') or ''; s=r.get('sequence_number'); n=str(r['target_name']).replace('TIC','').strip()
        if not u.endswith('.fits') or 'fast' in u or s is None or int(s)>130 or n not in inv: continue
        D[inv[n]][1].setdefault(str(int(s)),{})[r['provenance_name']]=u
    json.dump(D,open(fn,'w')); print(a,len(R),round(time.time()-t0),flush=True)
print('RESULT',len(D),'with files',sum(bool(v[1]) for v in D.values()))
