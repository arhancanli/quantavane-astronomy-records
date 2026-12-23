"""check2: raw rows -> blind visits file (ids only, offsets instead of positions; the shuffled copies get their visits' dates in random order). Prints nothing that opens the key."""
import json,csv,glob,random,math,numpy as np
S='scratch/c2b/'; L=json.load(open(S+'KEY_SEALED.json')); raw={}
for tab in ('allwise_p3as_mep','neowiser_p1bs_psd'):
    for f in sorted(glob.glob(S+tab+'_*.csv')):
        for r in csv.DictReader(open(f)): raw.setdefault(int(r['n']),[]).append(({k.replace('_ep',''):v for k,v in r.items()},tab[0]=='a'))
ix={r['source_id']:i for i,r in enumerate(L) if r['kind']!='shuffled'}; O={}
F=lambda x: float(x) if x not in ('',None) else np.nan
for r in L:
    R=raw.get(ix.get(r['source_id'],-1),[]); ra0,de0=float(r['ra']),float(r['dec']); pmr,pmd=F(r['pmra']) or 0,F(r['pmdec']) or 0; pmr=0 if pmr!=pmr else pmr; pmd=0 if pmd!=pmd else pmd; ep=F(r['ref_epoch']); X=[]
    byt={}
    for q,old in R:
        t=2000+(F(q['mjd'])-51544.5)/365.25; dx=((F(q['ra'])-ra0)*math.cos(math.radians(de0)))*3600-pmr*(t-ep)/1000; dy=(F(q['dec'])-de0)*3600-pmd*(t-ep)/1000; byt.setdefault((round(F(q['mjd']),6)),[]).append((math.hypot(dx,dy),dx,dy,q,old))
    for m,v in byt.items():
        d,dx,dy,q,old=min(v,key=lambda z:z[0])
        if d>4: continue
        if not old and F(q['qual_frame'])<=0: continue
        if F(q['qi_fact'])<0.5 or F(q['saa_sep'])<=0: continue
        mm=(q['moon_masked'] or '00').strip().zfill(2); cc=(q['cc_flags'] or '0000').ljust(4,'0'); b=[]
        for k in (1,2):
            a,e,c=F(q[f'w{k}mpro']),F(q[f'w{k}sigmpro']),F(q[f'w{k}rchi2']); ok=a==a and e==e and (c!=c or c<8) and mm[k-1]=='0'; b+=[a if ok else None,e if ok else None,cc[k-1].isupper()]
        X.append([m,dx,dy]+b+[len(v)])
    X.sort(); V=[]; 
    for x in X:
        if V and x[0]-V[-1][-1][0]<30: V[-1].append(x)
        else: V.append([x])
    T=[float(np.mean([x[0] for x in v])) for v in V]
    if r['kind']=='shuffled': random.Random(r['shift_seed']).shuffle(T); o=np.argsort(T); T=[T[i] for i in o]; V=[V[i] for i in o]
    O[r['id']]=[dict(t=2000+(t-51544.5)/365.25,rows=v) for t,v in zip(T,V)]
json.dump(O,open(S+'blind_visits.json','w')); print('positions',len(O),'with data',sum(len(v)>5 for v in O.values()),'exposures',sum(len(x['rows']) for v in O.values() for x in v))
