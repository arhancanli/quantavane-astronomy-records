"""Matched ordinary quasars (Milliquas v8 at VizieR CfA) and long-period star controls (ASAS-SN II/366). No light curve is touched."""
import csv,urllib.request,urllib.parse,time,os,json,numpy as np,sys
V='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'
def viz(**k):
    k={a.replace('__','-'):b for a,b in k.items()}
    for t in range(4):
        try: x=urllib.request.urlopen(urllib.request.Request(V+urllib.parse.urlencode(k),headers={'User-Agent':'python-client'}),timeout=60).read().decode('latin1'); break
        except Exception as e: err=e; time.sleep(8)
    else: raise err
    L=[l for l in x.split('\n') if l and l[0]!='#']; 
    if len(L)<4: return []
    h=L[0].split('\t'); return [dict(zip(h,[c.strip() for c in l.split('\t')])) for l in L[3:]]
def hms(s,f): a=[float(x) for x in s.replace('+','').replace('-','').split()]; v=(a[0]+a[1]/60+a[2]/3600)*f; return -v if s.strip()[0]=='-' else v
C=[r for r in csv.DictReader(open('data/cand_pos.csv'))]; G=[r for r in C if r['id'][0]=='G']
bad=np.array([[float(r['ra_use']),float(r['dec_use'])] for r in csv.DictReader(open('data/other_records/jadamba/gaia-dr4-periodic-quasars-1.0.1/data/candidates.csv')) if r['ra_use']])
def sep(a,b,r,d): return np.hypot((r-a)*np.cos(np.radians(b)),d-b)
o='data/controls_raw.json'; J=json.load(open(o)) if os.path.exists(o) else {}
for r in G:
    if r['id'] in J: continue
    ra,de,z,m=float(r['ra']),float(r['dec']),float(r['z']),float(r['mag']); out=[]
    for rad in (1.5,3.0):
        q=viz(**{'-source':'VII/294/catalog','-c':'%.5f%+.5f'%(ra,de),'-c.rd':rad,'-out':'RAJ2000,DEJ2000,Name,Type,Rmag,Bmag,z','-out.max':4000,'Rmag':'%.2f..%.2f'%(m-.5,m+.5),'z':'%.3f..%.3f'%(max(0.01,z-.3),z+.3)})
        for c in q:
            try: a,b,rm,zz=float(c['RAJ2000']),float(c['DEJ2000']),float(c['Rmag']),float(c['z'])
            except: continue
            if c['Type'][:1] not in 'QA' or 'B' in c['Type'] or sep(ra,de,a,b)<.02 or sep(a,b,bad[:,0],bad[:,1]).min()<.003: continue
            out.append(dict(ra=a,dec=b,name=c['Name'],type=c['Type'],R=rm,z=zz,s=abs(rm-m)/.3+abs(zz-z)/.2+sep(ra,de,a,b)/2))
        if len(out)>=6: break
        time.sleep(1)
    J[r['id']]=sorted(out,key=lambda x:x['s'])[:6]; json.dump(J,open(o,'w')); time.sleep(1.5)
print('RESULT controls: objects',len(J),'with >=1:',sum(len(v)>0 for v in J.values()),'with >=3:',sum(len(v)>2 for v in J.values()),flush=True)
if not os.path.exists('data/miras.csv'):
    M=viz(**{'-source':'II/366/catv2021','-out':'RAJ2000,DEJ2000,Vmag,Amp,Per,Type,LKSL,HJD','-out.max':600,'Type':'=M','Per':'300..900','Vmag':'14.8..16.6','Amp':'>1.5','DEJ2000':'>-15'}); print('mira rows',len(M),list(M[0])[:40] if M else '')
    json.dump(M,open('data/miras_raw.json','w'))
