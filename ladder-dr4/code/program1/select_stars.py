"""Pick open clusters with bright members and their faint reference members (no DR4 numbers used here)."""
import csv,glob,numpy as np,json
D=(__import__('os').path.abspath(__import__('os').environ.get('WORK','work'))+'/program1/')
def rd(f):
    L=[l.rstrip('\n') for l in open(f,errors='ignore') if l.strip() and l[0]!='#']
    h=[x.strip() for x in L[0].split('\t')]; out=[]
    for l in L[3:]:
        v=l.split('\t')
        if len(v)>=len(h): out.append(dict(zip(h,[x.strip() for x in v])))
    return out
def F(x):
    try:return float(x)
    except: return np.nan
cl={c['ID']:c for c in rd(D+'hr_clusters.tsv')}
print('clusters',len(cl),'columns',list(next(iter(cl.values())))[:16])
good={i for i,c in cl.items() if c['Type']=='o' and 0.2<F(c['Plx'])<1.4 and int(c['N'])>=30}
print('type o, 0.2<plx<1.4, N>=30:',len(good))
br=[m for m in rd(D+'hr_mem_lt11.5.tsv') if m['ID'] in good and F(m['Prob'])>=0.5]
print('bright members G<11.5 in them',len(br),'clusters',len({m['ID'] for m in br}))
c=np.array([F(m['BPmag'])-F(m['RPmag']) for m in br]);g=np.array([F(m['Gmag']) for m in br])
for lo,hi in ((0,7),(7,8),(8,9),(9,10),(10,10.8),(10.8,11.5)):
    k=(g>=lo)&(g<hi); print(lo,hi,'all',k.sum(),'1.0<BPRP<2.2',(k&(c>1.0)&(c<2.2)).sum(),'blue<0.6',(k&(c<0.6)).sum())
ids={m['ID'] for m in br}
rng=np.random.default_rng(1); fa={}
for f in sorted(glob.glob(D+'hr_mem_1*.tsv')):
    n=0
    for m in rd(f):
        n+=1
        if m['ID'] in ids and F(m['Prob'])>=0.5: fa.setdefault(m['ID'],[]).append(m)
    print(f.split('/')[-1],n)
out=[]
for i in ids:
    L=sorted(fa.get(i,[]),key=lambda m:F(m['Gmag']))[:40]      # the 40 brightest faint members, G 13.5-17
    if len(L)<15: continue
    for m in L: out.append((m['GaiaDR3'],i,'f',m['Gmag'],F(m['BPmag'])-F(m['RPmag']),m['Prob']))
    for m in br:
        if m['ID']==i: out.append((m['GaiaDR3'],i,'b',m['Gmag'],F(m['BPmag'])-F(m['RPmag']),m['Prob']))
with open(D+'cluster_stars.csv','w') as f:
    w=csv.writer(f);w.writerow('dr3_id cluster kind G bprp prob'.split());w.writerows(out)
print('final stars',len(out),'bright',sum(o[2]=='b' for o in out),'faint',sum(o[2]=='f' for o in out),'clusters',len({o[1] for o in out}))
json.dump({i:cl[i] for i in {o[1] for o in out}},open(D+'clusters_used.json','w'))
