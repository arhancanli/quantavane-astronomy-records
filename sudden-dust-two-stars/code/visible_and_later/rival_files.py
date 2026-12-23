"""match both stars (and a control star) by number and by position against the FILES of the closest deposits; 10.5 s between requests to zenodo.org/records/."""
import urllib.request,urllib.parse,re,html,time,io,zipfile,gzip,tarfile,json,os
T=dict(J195819=(299.58151,37.85290),J085453=(133.72105,-41.44300),CONTROL_J063105=(97.77386,35.62460)); ID=dict(J195819='2072252760335820928',J085453='5524663853586024832',CONTROL_J063105='942553014312992000'); NM=('3137-2851','J195819.56','J085453.05'); num=re.compile(rb'-?\d{1,3}\.\d{3,}'); tot=0
def g(u,cap,to=100):
    global tot
    time.sleep(10.5); r=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client'}),timeout=to); b=b''
    while len(b)<cap:
        c=r.read(262144)
        if not c: break
        b+=c
    full=not r.read(1); r.close(); tot+=len(b); return b,full
def scan(name,b,st):
    st['files']+=1; st['lines']+=b.count(b'\n')
    for n,s in ID.items():
        if s.encode() in b: st['hits'].append(('NUMBER',n,name))
    for s in NM:
        if s.encode() in b: st['hits'].append(('NAME',s,name))
    for n,(a,d) in T.items():
        for m in re.finditer(rb'(?<![\d.])%d\.\d{2,}'%int(a),b):
            if abs(float(m.group())-a)<.003:
                w=b[max(0,m.start()-200):m.end()+200]
                if any(abs(float(x)-d)<.003 for x in num.findall(w)): st['hits'].append(('POSITION',n,name,w[150:260].decode('utf8','ignore'))); break
def deep(name,b,st,lv=0):
    l=name.lower()
    try:
        if l.endswith('.zip') and lv<3:
            z=zipfile.ZipFile(io.BytesIO(b))
            for i in z.infolist():
                if i.file_size<8e7 and not i.is_dir(): deep(name+'!'+i.filename,z.read(i),st,lv+1)
        elif l.endswith(('.tar.gz','.tgz','.tar')) and lv<3:
            for i in (t:=tarfile.open(fileobj=io.BytesIO(b))):
                if i.isfile() and i.size<8e7: deep(name+'!'+i.name,t.extractfile(i).read(),st,lv+1)
        elif l.endswith('.gz'): deep(name[:-3],gzip.decompress(b),st,lv+1)
        elif l.endswith(('.png','.jpg','.jpeg','.svg','.npz','.npy','.parquet','.fits','.pdf','.docx','.pkl')): st['unread'].append(name.split('/')[-1])
        else: scan(name,b,st)
    except Exception as e: st['unread'].append(name.split('/')[-1]+' '+repr(e)[:40])
P=[('25115524','Islam: no ASASSN-21qj-like brightenings'),('25563219','Flink: five stars'),('25562509','Flink: overlooked events v3'),('25540775','Pieck: dust, dips and glitches, SPHEREx'),('25119982','Pieck: outbursting extreme debris disk'),('25111020','Ajmera: strong warm dust'),('25370843','Skarada: dust occultations'),('25503098','Zarco: Gaia DR4 notes'),('25449910','Skitourer: partial Dyson swarms'),('25147065','Pinho: scorecard'),('25543987','Singh: J0706-5057'),('25560195','Flink: forecast 20,048 stars'),('25541296','Sun: Dyson spheres from binaries'),('25573205','Clinton: F star')]
R=json.load(open('rivals.json')) if os.path.exists('rivals.json') else {}
for i,w in P:
    if i in R: continue
    st=dict(what=w,files=0,lines=0,hits=[],unread=[],cut=[])
    try: t=g(f'https://zenodo.org/records/{i}',3e6)[0].decode('utf8','ignore')
    except Exception as e: print(i,w,'NOT ANSWERED',repr(e)[:80],flush=True); continue
    F=sorted({html.unescape(x) for x in re.findall(r'/records/%s/files/([^"?]*)'%i,t) if not x.endswith(('content','container')) and 'ptif' not in x and '/' not in x}); st['list']=F; st['title']=html.unescape(re.search(r'<title>(.*?)</title>',t,re.S).group(1)).strip()[:160]; scan('page',re.sub(r'<script.*?</script>','',t,flags=re.S).encode(),st)
    for f in F[:14]:
        if f.lower().endswith(('.png','.jpg','.svg','.pdf','.docx','.parquet','.fits')): st['unread'].append(f); continue
        if tot>1.4e8: st['cut'].append(f+' (budget)'); continue
        try: b,full=g(f'https://zenodo.org/records/{i}/files/{f}?download=1',3.2e7)
        except Exception as e: st['cut'].append(f+' '+repr(e)[:50]); continue
        if not full: st['cut'].append(f+' (over 32 MB)'); 
        if full or not f.endswith(('.zip','.gz','.tgz')): deep(f,b,st)
    R[i]=st; json.dump(R,open('rivals.json','w'),indent=1); print(i,w,'files read',st['files'],'lines',st['lines'],'hits',st['hits'][:4],'unread',len(st['unread']),st['unread'][:3],'cut',st['cut'][:3],'%.0f MB'%(tot/1e6),flush=True)
print('RESULT rv2 end',time.ctime(),flush=True)
