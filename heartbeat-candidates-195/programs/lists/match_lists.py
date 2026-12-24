"""all 399 stars against every list on disk by Gaia DR4/DR3/DR2 number, TIC, KIC, HD, HIP, TYC, BD name and by position (columns with degrees). own code"""
import sys; sys.path.append('./packages'); import logging; logging.disable(50)
import os,re,csv,json,io,zipfile,tarfile,gzip,glob,collections,subprocess,time,math
H='./'; O=H+'release_work/out/'; AL0=H+'check/out/tic_alias.json'; sys.path.insert(0,'./code')
T=list(csv.DictReader(open(H+'search/table.csv'))); csv.field_size_limit(10**9)
fa=AL0
if not os.path.exists(fa):
    import vpt_tess as V; al={}
    for a in range(0,len(T),100):
        for r in V.mast('Mast.Catalogs.Filtered.Tic',dict(columns='ID,ra,dec,GAIA,HIP,TYC,UCAC,TWOMASS,KIC,SDSS,ALLWISE,APASS',filters=[dict(paramName='ID',values=[x['tic'] for x in T[a:a+100]])])): al[str(r['ID'])]={k:r.get(k) for k in('ra','dec','GAIA','HIP','TYC','KIC','TWOMASS','UCAC')}
    json.dump(al,open(fa,'w'))
AL=json.load(open(fa)); print('alias rows',len(AL),'with DR2',sum(bool(a['GAIA']) for a in AL.values()),'KIC',sum(bool(a['KIC']) for a in AL.values()),'HIP',sum(bool(a['HIP']) for a in AL.values()),'TYC',sum(bool(a['TYC']) for a in AL.values()))
SI=json.load(open(H+'search/simbad/answers.json')); rows=SI['rows']; idx=collections.defaultdict(set); nm=collections.defaultdict(set); D={r['gaia_dr4']:r for r in T}
def key(s): return re.sub(r'[\s_]+','',s).upper()
for r in T:
    i=r['gaia_dr4']; idx[i].add(i); idx[r['tic']].add(i)
    if r['dr3']: idx[r['dr3']].add(i)
    a=AL.get(r['tic'],{})
    for k in('GAIA','KIC'):
        if a.get(k): idx[str(a[k])].add(i)
    if a.get('HIP'): nm[key('HIP%s'%a['HIP'])].add(i)
    if a.get('TYC'): nm[key('TYC'+'-'.join(str(int(x)) for x in str(a['TYC']).split('-')))].add(i)
    if a.get('TWOMASS'): nm[str(a['TWOMASS'])].add(i)
for x in rows:
    n=x[0].split()[-1]; g=idx.get(n,())
    for i in g:
        m=x[1] or ''; m=re.sub(r'^(V\*|\*\*|\*)\s*','',m); 
        if len(key(m))>4: nm[key(m)].add(i)
print('number keys',len(idx),'names',len(nm)); P=collections.defaultdict(list)
for r in T: P[(int(float(r['ra'])),int(math.floor(float(r['dec']))))].append(r)
def near(ra,de):
    for a in (-1,0,1):
        for b in (-1,0,1):
            for r in P.get((int(ra+a)%360,int(math.floor(de))+b),()):
                dr=(ra-float(r['ra'])+180)%360-180
                if math.hypot(dr*math.cos(math.radians(de)),de-float(r['dec']))*3600<8: yield r['gaia_dr4']
hits=collections.defaultdict(lambda:collections.defaultdict(list)); st=collections.Counter(); bad=[]
NM=re.compile(r'\b(?:HD|HIP|TYC|BD|CD|CPD)[\s_]*[+-]?\s*\d+(?:[\s-]+\d+){0,2}',re.I); TM=re.compile(r'\d{8}[+-]\d{7}')
def table(name,s):
    d='\t' if s[:3000].count('\t')>s[:3000].count(',') else ','
    L=[l for l in s.splitlines() if l.strip() and not l.startswith('#')]
    if len(L)<2: return
    h=[x.strip().strip('"').lower() for x in L[0].split(d)]
    def f(c):
        for k in c:
            for n,x in enumerate(h):
                if x==k: return n
    a=f(('ra','ra_deg','_raj2000','raj2000','ra_icrs','radeg','ra_j2000')); b=f(('dec','dec_deg','_dej2000','dej2000','de_icrs','dedeg','dec_j2000'))
    if a is None or b is None: return
    st['tables with positions']+=1
    for row in csv.reader(L[1:],delimiter=d):
        try: ra,de=float(row[a]),float(row[b])
        except Exception: continue
        if 0<=ra<=360 and -90<=de<=90:
            for i in near(ra,de): hits[i][name].append('POS '+' '.join(row)[:220])
def scan(name,b,dep=0):
    n=name.lower()
    if b[:6]==b'FAILED': bad.append((name,'failed download')); return
    if b[:2]==b'PK' and not n.endswith(('.xlsx','.npz')):
        try: z=zipfile.ZipFile(io.BytesIO(b)); [scan(name+'!'+k.filename,z.read(k),dep+1) for k in z.infolist() if k.file_size<1.5e8 and dep<3]
        except Exception as x: bad.append((name,repr(x)[:50]))
        return
    if b[:2]==b'\x1f\x8b':
        try: tf=tarfile.open(fileobj=io.BytesIO(b)); [scan(name+'!'+m.name,tf.extractfile(m).read(),dep+1) for m in tf if m.isfile() and m.size<1.5e8]; return
        except Exception:
            try: scan(name[:-3],gzip.decompress(b),dep+1)
            except Exception as x: bad.append((name,repr(x)[:50]))
            return
    if b[:4]==b'%PDF':
        try:
            from pypdf import PdfReader; s='\n'.join(p.extract_text() or '' for p in PdfReader(io.BytesIO(b)).pages)
        except Exception as x: bad.append((name,repr(x)[:50])); return
        if len(s)<200: bad.append((name,'pdf without text'))
    elif b[:4]==b'\x89PNG' or n.endswith(('.npz','.jpg','.jpeg','.png','.fits','.parquet','.npy','.pkl','.pickle','.ttf','.xlsx')):
        if n.endswith(('.parquet','.xlsx','.pkl')): bad.append((name,'kind not read'))
        return
    else: s=b.decode('utf8','ignore')
    st['files']+=1; st['chars']+=len(s)
    for l in s.splitlines():
        if len(l)>200000: l2=re.split(r'(?<=[}\]>])',l)
        else: l2=[l]
        for q in l2:
            for m in re.finditer(r'(?<![\d.])\d{5,19}(?!\d)',q):
                t=m[0].lstrip('0')
                if t in idx:
                    for i in idx[t]:
                        if len(t)<=8 and not re.search(r'tic|id|kic|star|target',name+q[:4000],re.I) and len(t)<7: continue
                        if len(hits[i][name])<4: hits[i][name].append(('#'+t+' '+q[max(0,m.start()-60):m.start()+200]).strip())
            for m in NM.finditer(q):
                k=key(m[0])
                if k in nm:
                    for i in nm[k]:
                        if len(hits[i][name])<4: hits[i][name].append('NAME '+m[0]+' '+q[max(0,m.start()-60):m.start()+160])
            for m in TM.finditer(q):
                if m[0] in nm:
                    for i in nm[m[0]]:
                        if len(hits[i][name])<4: hits[i][name].append('2MASS '+q[:200])
    if n.endswith(('.csv','.tsv','.txt')) or '!' in name and ',' in s[:500]: 
        try: table(name,s)
        except Exception as x: bad.append((name,'table '+repr(x)[:40]))
if __name__=='__main__':
    roots=sys.argv[1:] or [H+'search/rivals',H+'check/rivals',H+'release_work/newrivals',H+'data/lit',H+'paper/lit']; F=sorted({f for r in roots for f in glob.glob(r+'/**/*',recursive=True) if os.path.isfile(f)}); F+=[H+'data/known_hb.csv',H+'data/known_extra_tic.txt',H+'data/dr4_hb_class.csv',H+'paper/catalogue.csv','./notes/obsnotes_copy.csv']
    for f in F:
        if '_x/' in f or re.search(r'/figures/|/ANC/[^/]*pdf$',f): continue   # unpacked copies of zips read anyway
        if os.path.getsize(f)<2e8: scan(f.replace(H,''),open(f,'rb').read())
    json.dump({k:dict(v) for k,v in hits.items()},open(O+'match.json','w'),indent=0); by=collections.defaultdict(set)
    for i,d in hits.items():
        for f in d: by[f].add(i)
    for f in sorted(by,key=lambda f:-len(by[f])): print(len(by[f]),f[-120:])
    print('not read',len(bad),bad[:40]); print('RESULT match',dict(st),'stars hit',len(hits),time.ctime())
