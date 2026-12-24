"""common helpers of search: the paper's test program (hb_test) pointed at search/data/lc, light curves read from the public bucket"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[k]='1'
import sys,json,csv,time,urllib.request,urllib.parse,urllib.error,numpy as np,threading
H0=os.path.expanduser('./'); F2=H0+'search/'; sys.path[:0]=[H0+'code',F2+'second']
import hb_test as T, summary as S; T.H=F2.rstrip('/'); V=T.V; _vget=V.get; NET=dict(n=0,b=0); LK=threading.Lock()
Q={r['source_id']:r for r in csv.DictReader(open(H0+'data/ranked.csv'))}; S.Q.update(Q)
def s3key(u):
    if u.startswith('mast:HLSP/'): return 'mast/hlsp/'+u[10:]
    f=u.split('/')[-1]
    if f.startswith('tess') and '-s_lc' in f: p=f.split('-'); t=p[2]; return f"tess/public/tid/{p[1]}/{t[:4]}/{t[4:8]}/{t[8:12]}/{t[12:16]}/{f}"
def s3(k,rng=None,n=4):
    for i in range(n):
        try:
            z=urllib.request.urlopen(urllib.request.Request('https://stpubdata.s3.us-east-1.amazonaws.com/'+k,headers=dict({'User-Agent':'python-client'},**({'Range':'bytes=%d-%d'%rng} if rng else {}))),timeout=60).read()
            with LK: NET['n']+=1; NET['b']+=len(z)
            return z
        except urllib.error.HTTPError as e:
            if e.code in(403,404): return None
            er=e
        except Exception as e: er=e
        time.sleep(2*(i+1))
    raise er
def vget(u,*a,**k):
    if '?uri=' in u:
        q=urllib.parse.unquote(u.split('?uri=')[1]); key=s3key(q); d=s3(key) if key else None
        if d: return d
    return _vget(u,*a,**k)
V.get=vget
def files(tics):
    """{tic:{sector:{prov:uri}}}, 20 stars a query, as in the cloud program"""
    o={str(t):{} for t in tics}; R=V.mast('Mast.Caom.Filtered',dict(columns='target_name,provenance_name,sequence_number,dataURL',filters=[dict(paramName='target_name',values=list(o)),dict(paramName='dataproduct_type',values=['timeseries']),dict(paramName='obs_collection',values=['HLSP','TESS']),dict(paramName='provenance_name',values=['QLP','TESS-SPOC','SPOC'])]))
    for r in R:
        u=r.get('dataURL') or ''; s=r.get('sequence_number'); n=str(r['target_name']).replace('TIC','').strip()
        if u.endswith('.fits') and 'fast' not in u and s is not None and int(s)<130 and n in o: o[n].setdefault(int(s),{})[r['provenance_name']]=u
    return o
def verdicts(): return list(csv.DictReader(open(F2+'out/verdicts.csv')))
