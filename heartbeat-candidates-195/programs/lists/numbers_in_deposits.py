"""every number string (Gaia DR3/DR4 id, TIC, HD) in every rival file against our PASS stars. zips are opened in their own folder; pdf by pypdf, tar.gz unpacked in memory"""
import os,sys,tarfile; REL=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; PDF=[]; sys.path.insert(0,REL+'../search/code'); from hbx import *; import re,zipfile,io
ROOTS=[F2+'rivals/',H0+'check/rivals/',REL+'newrivals/']; P={v['id']:v for v in verdicts() if v['cls'] in('pass','loose','pulse')}; G={i:i for i in P}; TC={v['tic']:i for i,v in P.items()}
m3=F2+'out/dr3.json'; D3=json.load(open(m3)) if os.path.exists(m3) else {}
for a,b in D3.items(): G[b]=a
OKF=r'\.(csv|txt|tsv|md|json|dat|pdf|tex|jsonl|html)$'; TAR=[]; BAD=[]; H={}
for D,nm in [(D,n) for D in ROOTS for n in sorted(os.listdir(D))]:
    d=D+nm
    if not os.path.isdir(d): continue
    nf=nn=0
    for r,_,F in os.walk(d):
        for f in F:
            if open(r+'/'+f,'rb').read(6)==b'FAILED': BAD.append(nm+'/'+f); continue   # a failed download is not a list without our stars
            if f.endswith('.zip'): Z=zipfile.ZipFile(r+'/'+f); T=((i.filename,Z.read(i)) for i in Z.infolist() if not i.is_dir() and i.file_size<6e7 and re.search(OKF,i.filename,re.I))
            elif re.search(r'\.(tar\.gz|tgz)$',f): Z=tarfile.open(r+'/'+f); TAR.append(f); T=((m.name,Z.extractfile(m).read()) for m in Z if m.isfile() and m.size<6e7 and re.search(OKF,m.name,re.I))
            elif re.search(OKF,f,re.I): T=[(f,open(r+'/'+f,'rb').read())]
            else: continue
            N=set(); one=0   # one member of an archive in memory at a time
            for fn,b in T:
                if fn.lower().endswith('.pdf'):
                    from pypdf import PdfReader
                    try: u='\n'.join(p.extract_text() or '' for p in PdfReader(io.BytesIO(b)).pages); PDF.append((fn,len(u)))
                    except Exception as e: print('pdf not read',f,fn,repr(e)[:60]); continue
                else: u=b.decode('utf8','ignore')
                one=1; N|=set(re.findall(r'(?<![\d.])\d{6,19}(?!\d)',u))
            nf+=one; nn+=len(N)
            for n in N:
                n1=n.lstrip('0'); i=G.get(n1) if len(n1)>12 else TC.get(n1)
                if i: H.setdefault(i,set()).add(nm+'/'+f)
    print(nm,'files',nf,'numbers',nn,'our stars hit',sum(any(z.startswith(nm+'/') for z in s) for s in H.values()),'of which PASS',sum(any(z.startswith(nm+'/') for z in s) and P[i]['cls']=='pass' for i,s in H.items()),flush=True)
json.dump({i:sorted(s) for i,s in H.items()},open(REL+'out/rival_hits.json','w'),indent=0)
for i,s in H.items():
    if P[i]['cls']=='pass': print(i,P[i]['tic'],'P%.3f'%float(P[i]['P']),sorted(s)[:6])

print('failed downloads, NOT read:',BAD); print('pdf files read',len(PDF),'with less than 200 characters',[p for p in PDF if p[1]<200],'| tar files',TAR); print('RESULT rivals repaired, stars of the 399 hit',sum(P[i]['cls']=='pass' for i in H))
