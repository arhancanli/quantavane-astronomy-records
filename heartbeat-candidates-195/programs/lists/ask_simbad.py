"""names, types and paper counts of the 399 stars in SIMBAD (official mirror simbad.idia.ac.za, TAP), 40 at a time, control EX Hya in every batch; resumable"""
import csv,json,os,time,urllib.request,urllib.parse
D=os.path.expanduser('./search/'); O=D+'simbad/answers.json'; A=json.load(open(O)) if os.path.exists(O) else {'rows':[],'asked':[]}
R=list(csv.DictReader(open(D+'table.csv'))); ids=[]
for r in R:
    ids.append((r['gaia_dr4'],['Gaia DR3 '+(r['dr3'] or r['gaia_dr4']),'Gaia DR2 '+(r['dr3'] or r['gaia_dr4']),'TIC '+r['tic']]))
todo=[x for x in ids if x[0] not in A['asked']]; print('todo',len(todo),flush=True)
for i in range(0,len(todo),40):
    b=todo[i:i+40]; n=[k for _,l in b for k in l]+['V* EX Hya']
    q="SELECT i.id,b.main_id,b.otype,b.sp_type,b.nbref FROM ident AS i JOIN basic AS b ON b.oid=i.oidref WHERE i.id IN ("+','.join("'%s'"%k for k in n)+")"
    for t in range(3):
        try:
            u=urllib.request.Request('https://simbad.idia.ac.za/simbad/sim-tap/sync',urllib.parse.urlencode(dict(request='doQuery',lang='adql',format='json',maxrec=2000,query=q)).encode(),headers={'User-Agent':'python-urllib'})
            j=json.loads(urllib.request.urlopen(u,timeout=170).read()); d=j['data']; ok=any('EX Hya' in x[0] for x in d)
            print(time.strftime('%H:%M'),i,'rows',len(d),'control',ok,flush=True)
            if ok: A['rows']+=[x for x in d if 'EX Hya' not in x[0]]; A['asked']+=[x[0] for x in b]; json.dump(A,open(O,'w')); break
        except Exception as e: print(time.strftime('%H:%M'),i,'ERR',repr(e)[:120],flush=True)
        time.sleep(30)
    time.sleep(12)
print('RESULT asked',len(A['asked']),'of',len(ids),'rows',len(A['rows']))
