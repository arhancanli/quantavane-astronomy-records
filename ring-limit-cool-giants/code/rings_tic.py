"""TIC catalogue row per star (MAST /api/v0): TIC and KIC numbers, Tmag, for stars that need them -> data/tic.json (resumable)"""
import pandas as pd,json,urllib.request,urllib.parse,time,os
F='data/tic.json'; D=json.load(open(F)) if os.path.exists(F) else {}
S=pd.read_csv('data/sample.csv').drop_duplicates('hostname'); S=S[(S.disc_facility.isin(['Kepler','EU']))|S.tic_id.isna()|S.sy_tmag.isna()|S.hostname.str.contains('Kepler|KOI|KIC')]
print(len(S),flush=True)
for r in S.itertuples():
    if r.hostname in D: continue
    q=dict(service='Mast.Catalogs.Tic.Cone',params=dict(ra=r.ra,dec=r.dec,radius=.004),format='json',pagesize=50,page=1); t0=time.time()
    try: d=json.loads(urllib.request.urlopen(urllib.request.Request('https://mast.stsci.edu/api/v0/invoke',urllib.parse.urlencode(dict(request=json.dumps(q))).encode(),{'User-Agent':'python-client'}),timeout=90).read())['data']
    except Exception as x: print('ERR',r.hostname,repr(x)[:80],flush=True); time.sleep(3); continue
    d=[x for x in d if x.get('Tmag')]; d.sort(key=lambda x:x['Tmag']+x['dstArcSec']/3)
    if d: x=d[0]; D[r.hostname]=dict(tic=x['ID'],kic=x.get('KIC'),tmag=x['Tmag'],gaia=x.get('GAIA'),d=x['dstArcSec'],teff=x.get('Teff'),rad=x.get('rad')); json.dump(D,open(F,'w'))
    print(r.hostname,D.get(r.hostname),'%.1fs'%(time.time()-t0),flush=True)
print('RESULT tic done',flush=True)
