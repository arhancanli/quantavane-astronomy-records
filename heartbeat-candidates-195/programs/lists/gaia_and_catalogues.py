"""prior knowledge of the PASS stars: Gaia DR3 number/orbit/class, DR4 class, VSX, SIMBAD, TESS eclipsing binaries, IJspeert 2021, OGLE heartbeat list, by position (CDS X-Match, 15 arcsec) and by number"""
from hbx import *; sys.path.insert(0,os.path.expanduser('./code')); from tapr import q; import io,re,collections
P=[v for v in verdicts() if v['cls']=='pass']; I=','.join(v['id'] for v in P); out={v['id']:dict(tic=v['tic']) for v in P}
def tab(t): return None if t.startswith('ERR') else list(csv.DictReader(io.StringIO(t)))
nb=tab(q(f"select source_id,dr3_source_id,angular_distance from gaiadr4.dr3_neighbourhood where source_id in ({I})",5000,4)); print('dr3 neighbours',nb and len(nb))
if nb:
    m={}
    for x in nb:
        if x['source_id'] not in m or float(x['angular_distance'])<m[x['source_id']][1]: m[x['source_id']]=(x['dr3_source_id'],float(x['angular_distance']))
    json.dump({a:b for a,(b,_) in m.items()},open(F2+'out/dr3.json','w')); J=','.join(b for b,_ in m.values()); inv={b:a for a,(b,_) in m.items()}
    d=tab(q(f"select source_id,nss_solution_type,period,eccentricity from gaiadr3.nss_two_body_orbit where source_id in ({J})",5000,4)); e=tab(q(f"select source_id,best_class_name from gaiadr3.vari_classifier_result where source_id in ({J})",5000,4)); print('dr3 orbits',d and len(d),'dr3 var',e and len(e))
    for x in out: out[x].update(dr3=m.get(x,('',))[0],dr3orb='none' if d is not None else 'FAILED',dr3var='none' if e is not None else 'FAILED')
    for x in d or []: out[inv[x['source_id']]]['dr3orb']=x['nss_solution_type']+' %.4f'%float(x['period'] or 'nan')
    for x in e or []: out[inv[x['source_id']]]['dr3var']=x['best_class_name']
a=tab(q(f"select source_id,classifier_best_class_name from gaiadr4.vari_classifier_result where source_id in ({I})",3000,4,85)); b=tab(q(f"select source_id,frequency from gaiadr4.vari_eclipsing_binary where source_id in ({I})",3000,4,85)); print('dr4 class',a and len(a),'dr4 eb',b and len(b))
for x in out: out[x].update(dr4var='none' if a is not None else 'FAILED',dr4eb='none' if b is not None else 'FAILED')
for x in a or []: out[x['source_id']]['dr4var']=x['classifier_best_class_name'] or 'variable, no class'
for x in b or []: out[x['source_id']]['dr4eb']=x['frequency']
up='id,ra,dec\n'+'\n'.join('%s,%s,%s'%(v['id'],Q[v['id']]['ra'],Q[v['id']]['dec']) for v in P); bd='xx7f3a'
def xm(cat,rad):
    B=b''.join(f'--{bd}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{z}\r\n'.encode() for k,z in dict(request='xmatch',distMaxArcsec=rad,RESPONSEFORMAT='csv',cat2=cat,colRA1='ra',colDec1='dec').items())+f'--{bd}\r\nContent-Disposition: form-data; name="cat1"; filename="a.csv"\r\nContent-Type: text/csv\r\n\r\n{up}\r\n--{bd}--\r\n'.encode()
    for k in range(3):
        try: return list(csv.DictReader(io.StringIO(urllib.request.urlopen(urllib.request.Request('http://cdsxmatch.u-strasbg.fr/xmatch/api/v1/sync',B,{'User-Agent':'python-client','Content-Type':'multipart/form-data; boundary='+bd}),timeout=120).read().decode('utf8','ignore'))))
        except Exception as e: er=repr(e)[:100]; time.sleep(5)
    print(cat,'FAILED',er); return None
for nm,cat,rad,cols in (('vsx','vizier:B/vsx/vsx',15,('Name','Type','Period')),('simbad','simbad',5,('main_id','main_type','sp_type','nbref')),('tesseb','vizier:J/ApJS/258/16/tess-ebs',15,('TIC','Per','Morph')),('ijspeert','vizier:J/A+A/652/A120/table2',15,None),('ogle','vizier:J/ApJS/259/16/table1',15,None),('kirk','vizier:J/AJ/151/68/kebc3',15,('KIC','HB'))):
    r=xm(cat,rad); print(nm,r if r is None else len(r),(list(r[0])[:14] if r else ''),flush=True)
    for x in out: out[x][nm]='none' if r is not None else 'FAILED'
    for x in sorted(r or [],key=lambda z:-float(z['angDist'])): out[x['id']][nm]=x['angDist']+'" '+' '.join(str(x.get(c,'')).strip() for c in (cols or list(x)[4:9]))
json.dump(out,open(F2+'out/novel2.json','w'),indent=0)
kn=list(csv.DictReader(open(H0+'data/known_hb.csv'))); kt={r['tic'] for r in kn if r['tic']}|set(open(H0+'data/known_extra_tic.txt').read().split()); h4={l.split(',')[0] for l in open(H0+'data/dr4_hb_class.csv')}; pos=np.array([[float(r['ra']),float(r['dec'])] for r in kn if r['ra']])
for v in P:
    ra,de=float(Q[v['id']]['ra']),float(Q[v['id']]['dec']); d=np.hypot((pos[:,0]-ra)*np.cos(np.radians(de)),pos[:,1]-de)*3600
    if v['tic'] in kt or v['id'] in h4 or d.min()<15: print('IN PUBLISHED LIST',v['id'],v['tic'],kn[int(d.argmin())]['list'],round(d.min(),1),v['tic'] in kt,v['id'] in h4)
print('VSX types',collections.Counter(' '.join(o['vsx'].split()[1:]).split(' ')[-2] if o['vsx'] not in('none','FAILED') and len(o['vsx'].split())>3 else o['vsx'][:6] for o in out.values()).most_common(12)); print('dr4',collections.Counter(o['dr4var'] for o in out.values()).most_common(10)); print('RESULT novel2',len(out))
