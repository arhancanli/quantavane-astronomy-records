import requests,io,pandas as pd,re
S='scratch/coll2/'; R=requests.Session(); R.headers['User-Agent']='python-client'
def tap(q):
    r=R.get('https://irsa.ipac.caltech.edu/TAP/sync',params=dict(FORMAT='CSV',QUERY=q),timeout=85); return r.text
t=tap("select obs_id,obs_collection,energy_bandpassname,t_min,obs_publisher_did,s_ra,s_dec from spherex.obscore where 1=CONTAINS(POINT('ICRS',197.23,-60.55),s_region) and em_max>2.5e-6"); d=pd.read_csv(io.StringIO(t)); print(len(d),d.obs_publisher_did.iloc[0])
print(d.groupby('obs_collection').t_min.agg(['min','max','size'])); d.to_csv(S+'spxobs.csv',index=False); k=d.obs_publisher_did.str.replace("'", "")
print(tap("select top 2 p.planeid,p.productid,p.obs_publisher_did,a.uri from spherex.plane p join spherex.artifact a on a.planeid=p.planeid where p.obs_publisher_did='%s'"%k.iloc[0])[:900])
for c in ('spherex_dr1','spherex_qr3'):
    for i in (0,-1):
        r=d[d.obs_collection==c].iloc[i]; x=R.get('https://irsa.ipac.caltech.edu/datalink/links/spherex',params=dict(ID=r.obs_publisher_did),timeout=60).text; print(re.findall(r'https[^<"]*level2_[^<"]*',x))
