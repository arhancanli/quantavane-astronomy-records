# names and types: SIMBAD at IDIA by TAP, control EX Hya
import urllib.request,urllib.parse,sys
def tap(q):
    d=urllib.parse.urlencode(dict(request='doQuery',lang='adql',format='tsv',query=q)).encode(); return urllib.request.urlopen(urllib.request.Request('https://simbad.idia.ac.za/simbad/sim-tap/sync',d,{'User-Agent':'research-script'}),timeout=100).read().decode()
N={'2M19333940+3931372':'ASOI-00054','2M23525775-1820023':'ASOI-07920','2M13003419+2843268':'ASOI-02359','2M03512993+2353572':'BDASOI-00150','2M11485250+5445584':'BDASOI-01920'}
def deg(n):
    r,d=n[2:10],n[10:]; return 15*(int(r[:2])+int(r[2:4])/60+int(r[4:])/360000),(-1 if d[0]=='-' else 1)*(int(d[1:3])+int(d[3:5])/60+int(d[5:])/36000)
L=['HD 91347','HD 19518','HD 218868','HIP 22907','HIP 92200','EX Hya','BD+29 2346','LP 387-32','G 100-32','LSPM J0553+1742']
q="SELECT i.id AS asked,b.main_id,b.otype,b.sp_type,b.ra,b.dec,b.rvz_radvel,b.nbref FROM ident AS i JOIN basic AS b ON b.oid=i.oidref WHERE i.id IN (%s)"%','.join("'%s'"%x for x in L); print(tap(q))
for n,a in N.items():
    r,d=deg(n); print(a,tap(f"SELECT TOP 3 b.main_id,b.otype,b.sp_type,b.nbref,(SELECT 1) FROM basic AS b WHERE 1=CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{r},{d},0.003))".replace(',(SELECT 1)','')).split('\n',1)[-1].strip())
s=','.join("'Gaia DR3 %s'"%x for x in ()); 
