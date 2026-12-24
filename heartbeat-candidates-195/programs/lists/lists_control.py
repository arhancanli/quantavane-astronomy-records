"""control of the list match: how many star rows each heartbeat list really holds on disk, and how many of them are among (a) our 399, (b) the stars the first took out as known. TIC of (b) from positions is not needed: Gaia number or position"""
import csv,json,re,glob,collections,math,os
H='./'; L=H+'data/lit/'; T={r['gaia_dr4']:r for r in csv.DictReader(open(H+'search/table.csv'))}; tic={r['tic'] for r in T.values()}; gid=set(T)
rk=list(csv.DictReader(open(H+'data/ranked.csv'))); kn=[r for r in rk if r['known']]; print('ranked',len(rk),'marked known',len(kn),collections.Counter(re.sub(r'[:\s].*','',r['known'])[:12] for r in kn))
def nums(files,pat=r'(?<![\d.])\d{6,19}(?![\d.]*\d)'):
    S=set()
    for f in files:
        for n in re.findall(pat,open(f,errors='ignore').read()): S.add(n.lstrip('0'))
    return S
for nm,g in (('Kalapotharakou 2611.37910','src_2611.37910/**/*.*'),('Solanki 2407.14421','src_2407.14421/**/*.tex'),('Callahan 2506.14869','src_2506.14869/**/*.*'),('Callahan 2608.12474','src_2608.12474/**/*.*'),('Li 2408.01019','src_2408.01019/**/*.tex'),('Li 2407.18621','src_2407.18621/**/*.tex'),('Li 2508.01156','src_2508.01156/**/*.tex'),('RNN 2505.04067','src_2505.04067/**/*.tex'),('Kolaczek 2012.11559','src_2012.11559/**/*.tex')):
    F=[f for f in glob.glob(L+g,recursive=True) if f.endswith(('.tex','.csv','.txt','.dat','.tsv','.mrt','.json'))]; S=nums(F); ks=nums([H+'data/known_extra_tic.txt'],r'\d+')
    print(nm,'files',len(F),'numbers',len(S),'in 399:',sorted(S&(tic|gid)),'csv rows',{os.path.basename(f):sum(1 for _ in open(f,errors='ignore'))-1 for f in F if f.endswith(('.csv','.txt','.tsv','.dat','.mrt'))})
d=list(csv.DictReader(open(H+'data/dr4_hb_class.csv'))); print('DR4 class HB rows',len(d),'prob>.5',sum(float(r['prob_hb'])>.5 for r in d),'in 399:',[r['source_id'] for r in d if r['source_id'] in gid]); 
k=list(csv.DictReader(open(H+'data/known_hb.csv'))); print('known_hb rows',len(k),collections.Counter(r['list'] for r in k)); n=0
for r in T.values():
    for x in k:
        try: a,b=float(x['ra']),float(x['dec'])
        except: continue
        if abs(b-float(r['dec']))<.01 and abs((a-float(r['ra'])+180)%360-180)*math.cos(math.radians(b))<.01: print('near a listed one (36 arcsec):',r['tic'],r['cls'],r['period_d'],x['list'],x['name'],x['P'])
S=json.load(open(H+'check/out/simref.json')); c=collections.Counter(b for q in S.values() for b in q)
print('papers with variables that hit stars called not known to vary:'); z=collections.defaultdict(list)
for i,q in S.items():
    for b,t in q.items():
        if re.search(r'variab|eclips|pulsat|heartbeat|ellips|delta Scuti|gamma Dor|rotation period|TESS',t,re.I) and T[i]['status']=='not known to vary': z[(b,t[:110])].append(T[i]['tic']+T[i]['cls'][0])
for k_,v in sorted(z.items(),key=lambda x:-len(x[1])): print(' ',k_[0],k_[1],len(v),v[:9])
