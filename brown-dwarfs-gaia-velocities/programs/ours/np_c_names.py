import json,csv,io,urllib.request,urllib.parse,re
T=json.load(open('data/testC.json')); X={o['sid']:o for o in json.load(open('data/xapC.json'))}; F=json.load(open('data/foreC.json'))
want=[s for s,t in T.items() if not t['known'] and (t['D']>=5 or t['passed'])]+[s for s,t in T.items() if t['known'] and t['passed']]
U='https://simbad.idia.ac.za/simbad/sim-tap/sync'
def tap(q): return list(csv.reader(io.StringIO(urllib.request.urlopen(urllib.request.Request(U,urllib.parse.urlencode(dict(request='doQuery',lang='adql',format='csv',query=q)).encode(),{'User-Agent':'research-script'}),timeout=90).read().decode())))
r=tap("SELECT i.id,b.main_id,b.sp_type,f.V,f.G,d.ids FROM ident AS i JOIN basic AS b ON i.oidref=b.oid LEFT JOIN allfluxes AS f ON f.oidref=b.oid LEFT JOIN ids AS d ON d.oidref=b.oid WHERE i.id IN ("+','.join(f"'Gaia DR3 {s}'" for s in want)+",'HD 40503')"); N={x[0].split()[-1]:x[1:] for x in r[1:]}
print('rows',len(N),'control',N.get('40503',['-'])[0]); out={}
for s in want:
    x=N.get(s); t=T[s]; ids=re.findall(r'(HD +\d+|HIP +\d+|GJ +[\d.]+|LHS +\d+|LP +[\d-]+|BD[+-]\d+ +\d+)',x[4]) if x else []; out[s]=dict(name=x[0] if x else '',ids=ids[:5]); print(s,'list name',t['name'],'| SIMBAD',x[:4] if x else None,ids[:4],'| our G %.2f'%t['G'],'sep',X[s]['m'][0][2],'| D %.0f f %.2f+-%.2f gain %.0f P %.1f M %.0f'%(t['D'],t['f'],t['sf'],t['gain'],t['P'],t['m'][2]),'PASS' if t['passed'] else '')
json.dump(out,open('data/namesC.json','w'))
