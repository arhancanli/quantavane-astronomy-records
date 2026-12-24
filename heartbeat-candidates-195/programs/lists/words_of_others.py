"""what the rivals say about each PASS star and about our 97 published ones -> out/rival_status.json"""
from hbx import *; import re,glob,collections
D3=json.load(open(F2+'out/dr3.json')); P={v['id']:v for v in verdicts() if v['cls']=='pass'}; T={v['tic']:i for i,v in P.items()}; G={i:i for i in P}; G.update({b:a for a,b in D3.items()}); C={c['tic']:c for c in csv.DictReader(open(H0+'paper/catalogue.csv'))}; CG={c['gaia_dr4_source_id']:c for c in C.values()}
o={i:[] for i in P}; pub=collections.defaultdict(list); V={(v:=x)['id']:v['cls'] for x in verdicts()}
def rows(f): return list(csv.DictReader(open(f)))
def who(r):
    for x in r.values():
        for n in re.findall(r'\d{5,19}',str(x)):
            n=n.lstrip('0')
            if len(n)>12 and n in G: return G[n]
            if len(n)>12 and n in CG: return CG[n]['tic']+'*'
    for k,x in r.items():
        if 'tic' in k.lower():
            n=re.sub(r'\D','',str(x)).lstrip('0')
            if n in T: return T[n]
            if n in C: return n+'*'
def add(nm,f,tag):
    L=rows(f); k=collections.Counter()
    for r in L:
        i=who(r)
        if not i: continue
        t=nm+':'+tag(r); k[t]+=1
        if i.endswith('*'): pub[i[:-1]].append(t)
        elif t not in o[i]: o[i].append(t)
    print(nm,os.path.basename(f),len(L),dict(k))
R=F2+'rivals/'; v2=R+'kadlec_hb32/astro-negative-results-and-hb32-v2.0.0_x/'; v1=R+'kadlec_v1/v1_x/'; print(os.listdir(v1)[:20])
f1=[f for f in glob.glob(v1+'*433*.csv')+glob.glob(v1+'*HB4*.csv')]; print('v1 lists',f1)
if f1: a={r['tic_id']:r['final_tier'] for r in rows(f1[0])}; b={r['tic_id']:r['final_tier'] for r in rows(v2+'HB433_VETTING_SUMMARY.csv')}; print('v1 stars',len(a),'same tier in v2',sum(a.get(t)==b[t] for t in b),'our PASS stars in v1',sum(t in T for t in a),'published 97 in v1',[t for t in a if t in C])
add('kadlec433',v2+'HB433_VETTING_SUMMARY.csv',lambda r:r['final_tier']); add('kadlec32',v2+'HB32_CONFIRMED_2SECTORS.csv',lambda r:'confirmed')
for f in sorted(glob.glob(R+'flanagan*/table.csv')): h=list(rows(f)[0]); print(h[:14]); add('flanagan'+('183' if '183' in f else '22'),f,lambda r:'listed')
for f in glob.glob(R+'wallner98/*.csv'): add('wallner',f,lambda r,f=f:os.path.basename(f))
for f in glob.glob(R+'ahuja/*.csv'): add('ahuja',f,lambda r:(r.get('type') or r.get('Type') or r.get('class') or 'listed')[:20]); 
for f in glob.glob(R+'coolican/*.csv'): add('coolican',f,lambda r:'listed')
for f in glob.glob(R+'russell/**/*.csv',recursive=True): add('russell',f,lambda r:'listed')
json.dump(o,open(F2+'out/rival_status.json','w')); print('PASS stars named by a rival as heartbeat:',sum(any(re.search('kadlec433:TIER_A|kadlec32|flanagan',t) for t in s) for s in o.values())); print('published 97:',dict(pub))
kt=[l.split('\t') for l in open(H0+'data/lit/kirk.tsv') if l[:1].isdigit()]; print('KIC list near 2077514065208914432:',[k for k in kt if abs(float(k[3 if len(k)>4 else 2])-float(Q['2077514065208914432']['ra']))<.002][:2])
