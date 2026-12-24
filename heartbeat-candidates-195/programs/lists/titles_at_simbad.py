"""titles of the papers SIMBAD links to each of the 399 stars (mirror idia, TAP, 40 stars a batch); control: HD 181793 = Gaia DR3 6445176465824182272 must show its heartbeat paper"""
import urllib.request,urllib.parse,json,csv,time,re,collections,sys
H='./'; T=list(csv.DictReader(open(H+'search/table.csv')))
def tap(q):
    for k in range(3):
        try: return urllib.request.urlopen(urllib.request.Request('https://simbad.idia.ac.za/simbad/sim-tap/sync',urllib.parse.urlencode(dict(request='doQuery',lang='adql',format='tsv',maxrec=50000,query=q)).encode(),{'User-Agent':'python-client'}),timeout=110).read().decode('utf8','ignore')
        except Exception as e: r='FAILED '+repr(e)[:100]; time.sleep(6)
    return r
ids=[]; 
for r in T: ids+=[('Gaia DR3 '+r['gaia_dr4'],r['gaia_dr4']),('TIC '+r['tic'],r['gaia_dr4'])]
nm=dict(ids); out=collections.defaultdict(dict); fail=0; CT="'Gaia DR3 6445176465824182272'"
for a in range(0,len(ids),60):
    L=','.join("'%s'"%x for x,_ in ids[a:a+60]); s=tap(f'select ident.id, ref.bibcode, ref.title from ident join has_ref on has_ref.oidref=ident.oidref join ref on ref.oidbib=has_ref.oidbibref where ident.id in ({L},{CT})')
    R=[l.split('\t') for l in s.splitlines()[1:]]; ok=any('181793' in l for l in s.splitlines())
    if s.startswith('FAILED') or not ok: fail+=1; print('batch',a,'control missing',s[:200].replace('\n',' '),flush=True); continue
    for r in R:
        if len(r)<3: continue
        n=re.sub(r'\s+',' ',r[0].strip('"')); i=nm.get(n)
        if i: out[i][r[1].strip('"')]=r[2].strip('"')
    time.sleep(2)
json.dump(out,open(H+'check/out/simref.json','w'),indent=0); print('RESULT stars with papers',len(out),'papers',sum(map(len,out.values())),'failed batches',fail)
c=collections.Counter(b for d in out.values() for b in d); D={r['gaia_dr4']:r for r in T}
for i,d in out.items():
    for b,t in d.items():
        if re.search(r'heartbeat|eccentric|ellips|eclips|tidal|periast|pulsat|variab|binar|spectrosc|orbit|tida',t,re.I) and c[b]<=12: print(D[i]['cls'],D[i]['tic'],b,t[:120],'|',D[i]['status'][:9])
