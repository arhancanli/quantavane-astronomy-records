"""One MAST /api/v0 position query per star: which TESS and Kepler light curves exist -> data/prod.jsonl (resumable)"""
import pandas as pd,json,urllib.request,urllib.parse,time,os,sys
F='data/prod.jsonl'; done={json.loads(l)['host'] for l in open(F)} if os.path.exists(F) else set()
S=pd.read_csv('data/sample.csv'); S=S[(S.sy_tmag<13)|S.sy_tmag.isna()|(S.disc_facility=='Kepler')].drop_duplicates('hostname')
def mast(ra,de):
    p=dict(service='Mast.Caom.Filtered.Position',params=dict(columns='*',position=f'{ra}, {de}, 0.0012',filters=[dict(paramName='dataproduct_type',values=['timeseries']),dict(paramName='obs_collection',values=['HLSP','TESS','Kepler'])]),format='json',pagesize=2000,page=1)
    d=urllib.parse.urlencode(dict(request=json.dumps(p))).encode()
    for k in range(4):
        try: return json.loads(urllib.request.urlopen(urllib.request.Request('https://mast.stsci.edu/api/v0/invoke',d,{'User-Agent':'python-client'}),timeout=90).read())['data']
        except Exception as x: err=x; time.sleep(5*(k+1))
    raise err
for r in S.itertuples():
    if r.hostname in done: continue
    try: L=mast(r.ra,r.dec)
    except Exception as x: print('ERR',r.hostname,repr(x)[:80],flush=True); continue
    o=[dict(c=x['obs_collection'],p=x['provenance_name'],s=x.get('sequence_number'),n=x['target_name'],u=x.get('dataURL'),t=[x['t_min'],x['t_max']],e=x.get('t_exptime'),i=x['obs_id']) for x in L if x['provenance_name'] in ('SPOC','TESS-SPOC','QLP','Kepler','KEPLER') or x['obs_collection']=='Kepler']
    open(F,'a').write(json.dumps(dict(host=r.hostname,o=o))+'\n')
print('RESULT list done',flush=True)
