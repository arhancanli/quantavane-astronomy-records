import requests,io,pandas as pd
S='scratch/coll2/'; R=requests.Session(); R.headers['User-Agent']='python-client'
d=pd.read_csv(S+'spxobs.csv'); out=[]
for i in range(0,len(d),60):
    ids=','.join("'%s'"%x for x in d.obs_publisher_did[i:i+60])
    r=R.post('https://irsa.ipac.caltech.edu/TAP/sync',data=dict(FORMAT='CSV',QUERY="select p.obs_publisher_did,a.uri from spherex.plane p join spherex.artifact a on a.planeid=p.planeid where a.uri like '%%level2_%%' and p.obs_publisher_did in (%s)"%ids),timeout=85)
    out.append(pd.read_csv(io.StringIO(r.text)))
o=pd.concat(out).drop_duplicates('obs_publisher_did'); d=d.merge(o,how='left'); print(len(d),d.uri.isna().sum()); d.to_csv(S+'spxuri.csv',index=False); d.to_csv('./data/spherex_sel.csv',index=False)
