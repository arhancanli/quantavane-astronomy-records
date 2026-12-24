"""Builds cloud/hb-full/run.py (one file, same mathematics as hb_test.py) and the input table."""
import csv,json,os,numpy as np
s=open('code/hb_test.py').read(); a=s.index('from astropy.io import fits'); b=s.index("if __name__ == '__main__':"); core=s[a:b]
v=open(os.path.expanduser('./code/vpt_tess.py')).read(); ga=v[v.index('def get('):v.index('def products(')]
S=open('code/summary.py').read(); vd=S[S.index('def verdict'):S.index("if __name__")]
core=core.replace("H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))","H = WORK").replace('V.get(','get(').replace("V.products(ra, de).items() if k < 130","{}.items()")
head='''"""Heartbeat stars at Gaia DR4 orbits, full list. Private, CPU, internet on. Reads ranked_full.csv (dataset hb-targets), TESS light curves from MAST with 2 connections. Output: results.jsonl (one line per star), lc/ (binned curves of passing stars only)."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import sys, json, csv, io, time, glob, threading, urllib.request, urllib.parse, concurrent.futures as cf, warnings, numpy as np; warnings.filterwarnings('ignore')
U={'User-Agent':'python-client'}; TMAX=float(os.environ.get('TMAX',11.2*3600)); NMAX=int(os.environ.get('NMAX',10**9)); SHARD=os.environ.get('SHARD','0/1'); T00=time.time(); WORK=os.environ.get('WORK','/cloud/working'); os.makedirs(WORK+'/data/lc',exist_ok=True)
'''
main='''
def bulk_tic(L):
    T={}
    for i in range(0,len(L),200):
        B=L[i:i+200]
        try: D=json.loads(get('https://mast.stsci.edu/api/v0/invoke',urllib.parse.urlencode(dict(request=json.dumps(dict(service='Mast.Tic.Crossmatch',data=dict(fields=[dict(name='ra',type='float'),dict(name='dec',type='float')],data=[dict(ra=float(x['ra']),dec=float(x['dec'])) for x in B]),params=dict(raColumn='ra',decColumn='dec',radius=.0015),format='json',pagesize=5000,page=1)))).encode(),4,300))['data']
        except Exception as e: print('TIC batch failed',i,repr(e)[:80],flush=True); continue
        ra=np.array([float(x['ra']) for x in B]); de=np.array([float(x['dec']) for x in B]); best={}
        for r in D:
            a,b=(r.get('MatchRA'),r.get('MatchDEC')) if r.get('MatchRA') is not None else (r.get('ra'),r.get('dec'))
            d=np.hypot((ra-a)*np.cos(np.radians(de)),de-b)*3600; j=int(np.argmin(d))
            if d[j]<5.5 and r.get('Tmag') and abs(r['Tmag']-float(B[j]['G']))<1.5 and (j not in best or d[j]<best[j][0]): best[j]=(d[j],str(r['MatchID']))
        for j,(d,t) in best.items(): T[B[j]['source_id']]=t
    return T
def files(B,T):
    inv={T[x['source_id']]:x['source_id'] for x in B if x['source_id'] in T}
    if not inv: return
    R=mast('Mast.Caom.Filtered',dict(columns='target_name,provenance_name,sequence_number,dataURL',filters=[dict(paramName='target_name',values=list(inv)),dict(paramName='dataproduct_type',values=['timeseries']),dict(paramName='obs_collection',values=['HLSP','TESS']),dict(paramName='provenance_name',values=['QLP','TESS-SPOC','SPOC'])]))
    for i in inv: PR[inv[i]]=[i,{}]
    for r in R:
        u=r.get('dataURL') or ''; s=r.get('sequence_number'); n=str(r['target_name']).replace('TIC','').strip()
        if u.endswith('.fits') and 'fast' not in u and s is not None and int(s)<130 and n in inv: PR[inv[n]][1].setdefault(str(int(s)),{})[r['provenance_name']]=u
if __name__=='__main__':
    fn=os.environ.get('DATA') or glob.glob('/cloud/input/**/ranked_full.csv',recursive=True)[0]; L=list(csv.DictReader(open(fn))); a,b=map(int,SHARD.split('/')); L=L[a::b][:NMAX]; Q={r['source_id']:r for r in L}
    fo=WORK+'/results.jsonl'; done=set()
    for f in glob.glob('/cloud/input/**/results*.jsonl',recursive=True)+[fo]:
        if os.path.exists(f): done|={json.loads(l)['id'] for l in open(f)}
    L=[r for r in L if r['source_id'] not in done]; print('START',len(L),flush=True); npass=nd=0
    with open(fo,'a') as g, cf.ThreadPoolExecutor(2) as ex:
        for c in range(0,len(L),200):
            if time.time()-T00>TMAX: print('time limit',flush=True); break
            C=L[c:c+200]; T=bulk_tic(C)
            for i in range(0,len(C),20):
                try: files(C[i:i+20],T)
                except Exception as e: print('files failed',c+i,repr(e)[:80],flush=True)
            J={ex.submit(one,v):v for v in C if v['source_id'] in PR}
            for j in cf.as_completed(J):
                k=J[j]['source_id']; p=f'{WORK}/data/lc/{k}.npz'
                try: r=j.result()
                except Exception as e: print('ERR',k,repr(e)[:80],flush=True); continue
                nd+=1; x=verdict(r); ok=bool(x and x['ok']); npass+=bool(ok and x['wok']); g.write(json.dumps(r)+'\\n'); g.flush()
                if not ok and os.path.exists(p): os.remove(p)
            PR.clear(); print(c+len(C),'tested',nd,'pass',npass,round(time.time()-T00),'s',flush=True)
    print('RESULT tested',nd,'pass',npass,flush=True)
'''
R=list(csv.DictReader(open('data/ranked.csv'))); t={r['source_id'] for r in csv.DictReader(open('data/l_new.csv'))}; L=[r for r in R if not r['known'] and r['source_id'] not in t and float(r['S_ppm'])>100 and float(r['dphi'])<.15]
sig=lambda r: float(r['S_ppm'])/np.hypot(60,60*10**(.2*(float(r['G'])-9))); L.sort(key=lambda r:-sig(r)); f=csv.DictWriter(open('cloud/hb-full/dataset/ranked_full.csv','w'),list(R[0])); f.writeheader(); f.writerows(L)
open('cloud/hb-full/run.py','w').write(head+ga+core.replace('PR = json.load(open(H + \'/data/products.json\')) if os.path.exists(H + \'/data/products.json\') else {}','PR = {}')+vd+main)
