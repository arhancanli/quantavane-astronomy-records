"""GCVS positions (CfA VizieR) for every Cepheid name -> nearest bright Gaia DR3 source -> data/ceph_ids.csv"""
import csv,re,subprocess,sys,io,time,math
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from tapr import q
D=(__import__('os').path.abspath(__import__('os').environ.get('WORK','work'))+'/program1/')
names=list(dict.fromkeys([r['name'] for f in ('ceph_r21.csv','ceph_r22b.csv') for r in csv.DictReader(open(D+f))]))
def g(n):
    a,c=n.split('-'); a='V%04d'%int(a[1:]) if re.match(r'V\d+$',a) else a
    return a+' '+c.capitalize() if c.upper() not in('CMA','TRA') else a+' '+{'CMA':'CMa','TRA':'TrA'}[c.upper()]
pos={}
for n in names:
    k=g(n)
    r=subprocess.run(['curl','-s','-m','30','-A','python-client','--get','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv','--data-urlencode','-source=B/gcvs/gcvs_cat','--data-urlencode','-out=GCVS,VarType,Period','--data-urlencode','-out.add=_RAJ,_DEJ','--data-urlencode','GCVS='+k],capture_output=True,text=True).stdout
    L=[l.split('\t') for l in r.split('\n') if l and l[0]!='#']
    L=[l for l in L[3:] if len(l)>=5]
    if L: pos[n]=[x.strip() for x in L[0]]
    else: print('no GCVS row',n,k)
    time.sleep(0.5)
print(len(names),len(pos),list(pos.items())[:2])
import json; json.dump(pos,open(D+'ceph_gcvs.json','w'))
