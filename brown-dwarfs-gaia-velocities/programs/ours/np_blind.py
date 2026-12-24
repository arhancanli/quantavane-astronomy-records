# visits of the matched stars. The VELOCITIES ARE HIDDEN: only times, errors, S/N, widths go to visits_blind.csv; the velocities go to visits_rv.csv, not to be opened before RULE.md is hashed
import gzip,json,csv
ids={o['ap'] for o in json.load(open('data/xap.json'))}
a=csv.writer(open('data/visits_blind.csv','w')); b=csv.writer(open('data/visits_rv.csv','w')); n=0
a.writerow(['ap','jd','e','snr','ncomp','fwhm','flag','teff','logg','tel']); b.writerow(['ap','jd','rv'])
for l in gzip.open('data/rv/ap_vis.tsv.gz','rt'):
    if l[:2] not in ('2M','AP') and l[0]!='2': continue
    x=[y.strip() for y in l.rstrip('\n').split('\t')]
    if len(x)<11 or x[0] not in ids: continue
    a.writerow([x[0],x[1],x[3],x[4],x[5],x[6],x[7],x[8],x[9],x[10]]); b.writerow([x[0],x[1],x[2]]); n+=1
print('visits',n,'stars',len(ids))
