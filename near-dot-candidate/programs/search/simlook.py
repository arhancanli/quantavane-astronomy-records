import csv,json,math,time,sys; sys.path.insert(0,'.')
from sim import q
P=[(r['id'],float(r['ra']),float(r['dec'])) for r in csv.DictReader(open('pos_main.csv'))]; R=[]; ok=0
for i in range(0,len(P),25):
    b=P[i:i+25]+[('ctl',187.27792,2.05239)]
    s="SELECT b.main_id,b.ra,b.dec,b.otype,b.rvz_redshift,b.nbref,b.sp_type FROM basic AS b WHERE "+' OR '.join(f"CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{a:.6f},{d:.6f},0.0012))=1" for _,a,d in b)
    for t in range(3):
        try: r=q(s,500); break
        except Exception as e: r=None; print('ERR',repr(e)[:80]); time.sleep(5)
    if r is None: continue
    ok+=any('3C 273' in x[0] for x in r)
    for x in r:
        for n,a,d in b:
            sep=math.hypot((x[1]-a)*math.cos(math.radians(d)),x[2]-d)*3600
            if sep<4.5: R.append([n,round(sep,1)]+x)
    time.sleep(1)
json.dump(R,open('simbad_main.json','w')); print('RESULT batches ok',ok,'of',math.ceil(len(P)/25),'rows',len(R),'objects',len({x[0] for x in R if x[0]!='ctl'}),'of',len(P))
