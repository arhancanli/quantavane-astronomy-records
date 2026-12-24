"""own recount from the raw files: results/full/results.jsonl (cloud), data/ranked.csv, pages/verdicts*.txt + key*.json, second/result.jsonl + key, out/pixels.jsonl. Nothing of search/code is imported"""
import json,csv,collections,math
H='./'; F=H+'search/'
Q={r['source_id']:r for r in csv.DictReader(open(H+'data/ranked.csv'))}
R={}; dup=0
for l in open(H+'results/full/results.jsonl'):
    r=json.loads(l); dup+=r['id'] in R; R[r['id']]=r
def rule(r,why=False):
    """printed rule in own words"""
    best=None
    for f in 'ps':
        p=r.get(f)
        if not p: continue
        z=p['F']/max(p['rmax'],1e-6); we=float(Q[r['id']]['w_e'])
        t={'beats40':p['nab']==0,'time':abs(p['dph'])<=p['win']+.5*p['wid'] or p['F']>=.9*p['Fall'],'positive':p['S']>0,'sin2i':p['s2i'] is not None and p['s2i']<1.15,'pass2':p['npas']>=2,'dir':abs(p['dw'])<max(30,3*we),'z':z>2}
        c=dict(ok=all(t.values()),z=z,flux=f,t=t,we=we,**{k:p[k] for k in('dw','dph','win','wid','npas','S','s2i','P','T0','F','rmax','rms')})
        if best is None or (c['ok'],c['z'])>(best['ok'],best['z']): best=c
    return best
V={i:rule(r) for i,r in R.items()}; PS=[i for i,v in V.items() if v and v['ok']]
print('rows',len(R),'dup',dup,'no data',sum(v is None for v in V.values()),'tested',sum(v is not None for v in V.values()),'PASS',len(PS))
T={r['gaia_dr4']:r for r in csv.DictReader(open(F+'table.csv'))}; print('table',len(T),'same set',set(T)==set(PS))
s1=''.join(open(F+'pages/verdicts.txt').read().split()); k1=json.load(open(F+'pages/key.json')); e1={k1[str(n+1)][1]:c for n,c in enumerate(s1) if k1[str(n+1)][0]=='pass'}
s2=''.join(open(F+'pages/verdicts2.txt').read().split()); k2=json.load(open(F+'pages/key2.json')); e2={k2[str(n+1)][1]:c for n,c in enumerate(s2) if k2[str(n+1)][0]=='pass'}
print('look1',len(s1),len(k1),collections.Counter(e1.values()),'look2',len(s2),len(k2),collections.Counter(e2.values()))
ky=json.load(open(F+'second/key.json')); SR=collections.defaultdict(list)
for l in open(F+'second/result.jsonl'): r=json.loads(l); SR[r['label']].append(r)
print('second rows',sum(map(len,SR.values())),'labels',len(SR),'double',sum(len(v)>1 for v in SR.values()),'missing',[ky[l]['id'] for l in ky if l not in SR])
S={ky[l]['id']:v[-1] for l,v in SR.items() if ky[l]['shift']==0}
PX=collections.defaultdict(list)
for l in open(F+'out/pixels.jsonl'): a=json.loads(l); PX[a['id']].append(a)
def pos(L):
    c=[(q['d'],math.hypot(q['err'],4)) for q in L if q['snr']>=3 and q['err']<=12]
    if not c: return 'UNCLEAR'
    off=[d-21>2*s for d,s in c]
    return 'OFF' if all(off) else 'ON' if any(d<=21 for d,_ in c) and not any(off) else 'UNCLEAR'
D={(o:=json.loads(l))['id']:o for l in open(F+'out/stars.jsonl')}
SV={'PULSE AT PREDICTED TIME':'yes','UNCLEAR':'unclear','NO PULSE':'no','PULSE AT OTHER PHASE':'other'}
out=[]
for i in PS:
    v=V[i]; q=Q[i]; z=v['z']; a,b=e1.get(i),e2.get(i); D_=D[i]
    eye=a if a in 'mn' else (a if z>=5 or D_['edom'] else {'y':a,'m':'m','n':'n'}.get(b,'NOT SEEN'))
    s=S.get(i); sv=SV[s['verdict']] if s else 'not run'; note=s['note'] if s else ''
    L=PX.get(i,[]); full=[x for x in L if not x['point'] and 'fail' not in x]; pt=[x for x in L if x['point'] and 'fail' not in x]; p1=pos(full); p2=pos(pt); p='not measured' if not(full or pt) else 'ON' if 'ON' in(p1,p2) else p1
    if eye in 'ye': c='C' if sv in('no','other') else 'pending' if p=='not measured' or sv=='not run' else 'C' if p!='ON' else 'B' if D_['edom'] else 'A'
    else: c='C' if eye=='m' else 'none'
    out.append(dict(id=i,tic=R[i]['tic'],cls_ref=c,cls_table=T[i]['cls'],eye1=a,eye2=b or '',eye=eye,z=round(z,3),second=sv,note=note,pos=p,pos_plain=p1,pos_point=p2,npix=len(L),edom=D_['edom'],deep=D_['deep'],npas=v['npas'],flux=v['flux'],fill=float(q['fill_peri']),S_pred=float(q['S_ppm']),e=float(q['e']),P=v['P'],P_gaia=float(q['P']),dw=v['dw'],we=v['we'],dph=v['dph'],win=v['win'],sel=T[i]['in_published_selection'],heat=T[i]['fits_heat_without_tide'],G=float(q['G']),status=T[i]['status'],K=float(q['K']),type=q['type']))
print('classes',collections.Counter(o['cls_ref'] for o in out)); print('different from table',[(o['id'],o['cls_ref'],o['cls_table']) for o in out if o['cls_ref']!=o['cls_table']])
A=[o for o in out if o['cls_ref']=='A']; print('A: second',collections.Counter(o['second'] for o in A),'notes',collections.Counter(o['note'] for o in A if o['second']!='yes'))
print('A: only by point-source mode',sum(o['pos_plain']!='ON' for o in A),'plain verdicts there',collections.Counter(o['pos_plain'] for o in A if o['pos_plain']!='ON'))
print('A: look basis: z>=5 (look 1 only)',sum(o['z']>=5 for o in A),'look2',sum(o['z']<5 for o in A),collections.Counter(o['eye'] for o in A))
print('A inside published cuts',sum(o['sel']=='1' for o in A),'fill>.45',sum(o['fill']>=.45 for o in A),'S<400',sum(o['S_pred']<=400 for o in A),'K<=8',sum(o['K']<=8 for o in A),'type',collections.Counter(o['type'] for o in A))
print('A with z 2-3',sum(o['z']<3 for o in A),'npas 2',sum(o['npas']==2 for o in A),'npas<=3',sum(o['npas']<=3 for o in A),'heat',sum(o['heat']=='1' for o in A))
b4={r['gaia_dr4']:r['cls'] for r in csv.DictReader(open(F+'table_before_pixels.csv'))}; print('moves',collections.Counter((b4[o['id']],o['cls_ref']) for o in out))
pe=[o for o in out if o['cls_ref']=='pending']; print('pending',[(o['id'],o['tic'],o['second'],o['pos'],o['npix'],o['edom']) for o in pe])
cl=[o for o in out if o['eye'] in 'ye']; print('positions of the clear ones',collections.Counter(o['pos'] for o in cl)); print('all C by reason',collections.Counter(('eye '+o['eye'] if o['eye']=='m' else 'second '+o['second'] if o['second'] in('no','other') else 'pos '+o['pos']) for o in out if o['cls_ref']=='C'))
w=csv.DictWriter(open(H+'check/out/recount.csv','w'),list(out[0])); w.writeheader(); w.writerows(out)
