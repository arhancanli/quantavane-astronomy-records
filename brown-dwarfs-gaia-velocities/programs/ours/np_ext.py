# set B: every low-mass astrometric orbit of nss_masses whose star is an APOGEE star with 3 or more visits (same star number), not in set A
import csv,json,glob,sys
ap={}
for l in open('data/rv/ap_star.tsv'):
    a=l.rstrip('\n').split('\t')
    if len(a)>=10 and a[9].strip().isdigit() and int(a[4])>=3: ap[a[9].strip()]=(a[0].strip(),int(a[4]),a[7].strip())
A={o['sid'] for o in json.load(open('data/xap.json'))}; n=0; out=[]; fs=glob.glob('data/low/96_*.csv')
for f in fs:
    for r in csv.DictReader(open(f)):
        n+=1; s=r['source_id']
        if s in ap and s not in A: out.append(dict(sid=s,ap=ap[s][0],nv=ap[s][1],G=float('nan'),H=ap[s][2],cand='',known=''))
u={o['sid']:o for o in out}; json.dump(list(u.values()),open('data/xapB.json','w')); print('slices',len(fs),'of 96; rows',n,'set B stars',len(u))
if len(fs)<96: sys.exit('RESULT ext INCOMPLETE')
s=open('code/np_elem.py').read().replace("data/xap.json","data/xapB.json").replace("'el_","'elB_"); open('code/np_elemB.py','w').write(s)
s=open('code/np_blind.py').read().replace("data/xap.json","data/xapB.json").replace('visits_','visitsB_'); open('code/np_blindB.py','w').write(s); print('RESULT ext ok')
