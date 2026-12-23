import sys,os,re,csv,json,time,urllib.request,urllib.parse,glob
sys.path.insert(0,'../../common'); import vpt_tess as V
B='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'; K=[]   # rows: list,name,tic,ra,dec,P,e
def tsv(nm,a):
    fn=f'data/lit/{nm}.tsv'
    r=urllib.request.urlopen(urllib.request.Request(B+a,None,{'User-Agent':'python-client'}),timeout=90).read().decode('utf8','ignore'); open(fn,'w').write(r)
    out=[];h=None
    for l in r.splitlines():
        if l.startswith('#') or not l.strip(): h=None if not l.strip() or l.startswith('#Table') else h; continue
        f=[x.strip() for x in l.split('\t')]
        if h is None: h=f;k=0;continue
        k+=1
        if k<=2: continue
        out.append(dict(zip(h,f)))
    print(nm,len(r),len(out),out[:1],flush=True); return out
def fl(x):
    try: return float(x)
    except: return None
for nm,a in (('vsx','-source=B/vsx/vsx&Type=~*HB*&-out=OID,Name,RAJ2000,DEJ2000,Type,max,Period&-out.max=5000'),('kirk','-source=J/AJ/151/68&HB=!%3D&-out=KIC,HB,Per,_RAJ2000,_DEJ2000&-out.max=5000'),('wrona','-source=J/ApJS/259/16&-out.max=3000&-out.add=_RAJ2000,_DEJ2000&-out.all'),('ks','-source=J/A%2BA/647/A12&-out.max=200&-out.add=_RAJ2000,_DEJ2000&-out.all')):
    try: R=tsv(nm,a)
    except Exception as e: print(nm,'FAIL',repr(e)); continue
    for r in R:
        if nm=='kirk' and not r.get('HB'): continue
        ra=fl(r.get('_RAJ2000') or r.get('RAJ2000')); de=fl(r.get('_DEJ2000') or r.get('DEJ2000')); P=fl(r.get('Period') or r.get('Per') or r.get('P'))
        if nm=='vsx' and not re.search(r'(^|[|/+])HB',r['Type']): continue
        K.append([nm,r.get('Name') or r.get('KIC') or r.get('ID') or r.get('OGLE') or '','',ra,de,P,None])
T={}   # tic -> (list,P,e)
for r in csv.DictReader(open('data/lit/src_2611.37910/ancillary_file/heartbeat_full_catalog.csv')): T.setdefault(r['tic_id'],('cnn26',float(r['P_days']),float(r['e'])))
def tex(i,nm):
    for f in glob.glob(f'data/lit/src_{i}/**/*.tex',recursive=True):
        for l in open(f,errors='ignore'):
            if l.lstrip().startswith('%'): continue
            m=re.match(r'\s*(?:TIC\s*)?\$?(\d{5,10})\b[^&]*(.*)',l) if ('&' in l or 'SBTABLE' in f) else None
            for t in ([m.group(1)] if m else [])+re.findall(r'TIC\s*~?(\d{6,10})',l):
                p=re.findall(r'\d+\.\d+',m.group(2)) if m and t==m.group(1) else []
                T.setdefault(t,(nm,float(p[0]) if p else None,None))
for i,nm in (('2506.14869','cal25'),('2608.12474','cal26'),('2407.14421','sol25'),('2508.01156','li42'),('2407.18621','li23'),('2408.01019','li5'),('2505.04067','rnn25')): tex(i,nm)
print('TIC ids',len(T)); ids=sorted(T); pos={}
for a in range(0,len(ids),200):
    for r in V.mast('Mast.Catalogs.Filtered.Tic',dict(columns='ID,ra,dec,Tmag,GAIA',filters=[dict(paramName='ID',values=ids[a:a+200])])): pos[str(r['ID'])]=(r['ra'],r['dec'],r.get('GAIA'),r.get('Tmag'))
    time.sleep(1)
for t,(nm,P,e) in T.items():
    if t in pos: K.append([nm,'TIC '+t,t,pos[t][0],pos[t][1],P,e])
print('resolved',len(pos)); K=[k for k in K if k[3] is not None]
csv.writer(open('data/known_hb.csv','w')).writerows([['list','name','tic','ra','dec','P','e']]+K)
from collections import Counter; print(Counter(k[0] for k in K))
