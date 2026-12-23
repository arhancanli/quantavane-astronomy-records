import json,urllib.request,urllib.parse,sys
U={'User-Agent':'python-client'}
def get(u,d=None):
    return urllib.request.urlopen(urllib.request.Request(u,d,U),timeout=80).read()
def mast(svc,par):
    r=json.loads(get('https://mast.stsci.edu/api/v0/invoke',urllib.parse.urlencode(dict(request=json.dumps(dict(service=svc,params=par,format='json',pagesize=5000,page=1)))).encode()))
    return r.get('data',r)
tic=sys.argv[1]; ra,de=sys.argv[2],sys.argv[3]
# TIC row and neighbours
L=mast('Mast.Catalogs.Filtered.Tic.Position',dict(columns='ID,ra,dec,Tmag,GAIA,GAIAmag,Teff,rad,mass,logg,lumclass,d,e_d,ebv,contratio,plx,Vmag',filters=[],ra=float(ra),dec=float(de),radius=0.0334))
import math
for r in L: r['dstArcSec']=round(3600*math.hypot((float(r['ra'])-float(ra))*math.cos(math.radians(float(de))),float(r['dec'])-float(de)),2)
print('TIC cone 120 arcsec',len(L))
for r in sorted(L,key=lambda r:r['dstArcSec'])[:14]: print({k:r.get(k) for k in ('ID','dstArcSec','Tmag','GAIAmag','GAIA','Teff','rad','mass','logg','lumclass','d','contratio')})
json.dump(L,open(f'data/tic_cone_{tic}.json','w'))
P=mast('Mast.Caom.Filtered.Position',dict(columns='*',position=f'{ra}, {de}, 0.0015',filters=[dict(paramName='dataproduct_type',values=['timeseries']),dict(paramName='obs_collection',values=['HLSP','TESS'])]))
rows=[(r.get('sequence_number'),r['provenance_name'],str(r['target_name']),r.get('t_exptime'),r.get('t_min'),r.get('t_max'),r.get('dataURL')) for r in P]
rows.sort(key=lambda r:(r[0] or 0,r[1])); json.dump(rows,open(f'data/products_{tic}.json','w'))
print('products',len(rows))
for r in rows: print(r[0],r[1],r[2],r[3],(r[6] or '')[-75:])
S=json.loads(get(f'https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={ra}&dec={de}&radius=0m'))
json.dump(S,open(f'data/cutsectors_{tic}.json','w'))
print('tesscut',[(int(s['sector']),int(s['camera']),int(s['ccd'])) for s in S.get('results',[])],S.get('msg'))
