"""(1) OGLE collection of eclipsing and ellipsoidal binaries (arXiv 2611.25024): ident tables, by position; (2) Gaia DR4 table of compact companion candidates (Pawlak et al., arXiv 2612.27483), by number;
(3) new Zenodo deposits of 19 to 24 December and the ones that could not be read before. Files only from the pages of the operators; 10 s between requests to Zenodo."""
import os,sys,csv,re,json,time,html,math,collections,urllib.request; R=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; H=os.path.dirname(R.rstrip('/'))+'/'; sys.path.insert(0,H+'common'); from tapr import q
T=list(csv.DictReader(open(H+'search/table.csv'))); assert len(T)==399
def g(u,to=120):
    for k in range(3):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client'}),timeout=to).read()
        except Exception as e: er=e; time.sleep(12); 
        if getattr(er,'code',0) in(404,410): break
    return ('FAILED '+repr(er)[:90]).encode()
# control stars: every ranked DR4 orbit (13,557 rows and more), to show that the match by position works
Q=list(csv.DictReader(open(H+'data/ranked.csv'))); cell=collections.defaultdict(list); ours={r['gaia_dr4'] for r in T}
for r in Q: cell[(int(float(r['ra'])*2),int(math.floor(float(r['dec'])*2)))].append((r['source_id'],float(r['ra']),float(r['dec']),r['P']))
def sexa(a,b): h=[float(x) for x in a.split(':')]; d=[float(x) for x in b.replace('-','').replace('+','').split(':')]; return 15*(h[0]+h[1]/60+h[2]/3600),(-1 if b.strip().startswith('-') else 1)*(d[0]+d[1]/60+d[2]/3600)
for f in ('blg','gd'):
    fn=R+f'lit/ogle/{f}_ident.dat'
    if not os.path.exists(fn): b=g(f'https://www.astrouw.edu.pl/ogle/ogle4/OCVS/{f}/ecl/ident.dat',300); open(fn,'wb').write(b)
    n=bad=0; hit=[]; near=[1e9,None]
    for l in open(fn,errors='ignore'):
        m=re.search(r'(\d\d:\d\d:\d\d\.\d+)\s+([+-]?\d\d:\d\d:\d\d\.\d+)',l)
        if not m: bad+=1; continue
        n+=1; ra,de=sexa(*m.groups())
        for a in(-1,0,1):
            for b in(-1,0,1):
                for s in cell.get((int(ra*2)+a,int(math.floor(de*2))+b),()):
                    d=math.hypot((ra-s[1])*math.cos(math.radians(de)),de-s[2])*3600
                    if d<10: hit.append((round(d,2),s[0],s[0] in ours,s[3],l[:60].strip()))
    print('OGLE',f,'bytes',os.path.getsize(fn),'rows',n,'without position',bad,'| ranked orbits within 10 arcsec',len(hit),'within 2:',sum(x[0]<2 for x in hit),'| of the 399:',[x for x in hit if x[2]],'| examples',sorted(hit)[:4],flush=True)
I=','.join(r['gaia_dr4'] for r in T); a=q('select count(*) as n from gaiadr4.vari_compact_companion',5,3); b=q(f'select source_id from gaiadr4.vari_compact_companion where source_id in ({I})',500,3); J=','.join(x['source_id'] for x in Q[:4000] if x['source_id'] not in ours); c=q(f'select count(*) as n from gaiadr4.vari_compact_companion where source_id in ({J})',5,3)
print('Pawlak table rows',a.split(),'| of the 399:',b.split(),'| control, 4,000 other orbits of the ranked list:',c.split(),flush=True)
for r in ('25581101','25501288','25557205','25575125','25488115','25496927','25545711','25545674','25580166','25579765','24955463','25082086','25298236','25299609','24757887'):
    d=R+'newrivals/'+r+'/'; os.makedirs(d,exist_ok=True); b=g('https://zenodo.org/records/'+r); time.sleep(10); s=b.decode('utf8','ignore'); open(d+'record.html','wb').write(b); t=html.unescape((re.search(r'<title>(.*?)</title>',s,re.S) or [0,s[:60]])[1]).strip()[:90]
    F=sorted({(a,html.unescape(x)) for a,x in re.findall(r'/records/(\d+)/files/([^"?&<> ]+)',s) if '/' not in x and not x.endswith('.ptif')}); out=[]
    for rr,f in F[:14]:
        if not re.search(r'\.(csv|txt|md|json|tex|zip|pdf|tsv|dat|gz)$',f,re.I): out.append(f+' (kind not read)'); continue
        p=d+re.sub(r'[^\w.\-]','_',urllib.request.unquote(f))
        if not os.path.exists(p):
            x=g(f'https://zenodo.org/records/{rr}/files/{f}?download=1'); time.sleep(10)
            if x[:6]!=b'FAILED' and len(x)<8e7: open(p,'wb').write(x)
            out.append(f'{f} {len(x)} {x[:36].decode("utf8","ignore") if x[:6]==b"FAILED" else ""}')
        else: out.append(f+' there')
    print(r,t,'|',out if F else 'NO FILES ON THE PAGE','| words:',[w for w in('restricted','embargo','removed','metadata-only') if w in s.lower()],flush=True)
print('RESULT more_lists',time.ctime(),flush=True)
