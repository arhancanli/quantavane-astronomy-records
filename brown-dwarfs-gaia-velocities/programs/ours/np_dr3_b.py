import sys,json,csv,io; sys.path.insert(0,'PATH_TO_TAP_HELPER'); from tapr import q
ids=json.load(open('data/idsB19.json'))+['1095314693111048704']; L=','.join(ids); out={}
for n,s in (('orbit',f"select source_id,nss_solution_type,period from gaiadr3.nss_two_body_orbit where source_id in ({L})"),('acceleration',f"select source_id,nss_solution_type from gaiadr3.nss_acceleration_astro where source_id in ({L})")):
    r=q(s,300,8,110)
    if r[:3]=='ERR': print(r[:150]); continue
    for x in csv.DictReader(io.StringIO(r)): out.setdefault(x['source_id'],[]).append(f"DR3 {n}"+(f" {float(x['period']):.0f} d" if x.get('period') else ''))
print('control UCAC4 783-020058 has a DR3 orbit:',out.pop('1095314693111048704',None)); json.dump(out,open('data/dr3B.json','w')); T=json.load(open('data/tableB.json')); [print(T[s]['name'],v) for s,v in out.items()]
