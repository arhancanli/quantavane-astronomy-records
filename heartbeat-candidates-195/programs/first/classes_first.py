"""classes A, B, C by the published rule, who is new, false alarms, second program -> table.csv and the RESULT lines"""
import os,sys; REL=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; sys.path.insert(0,REL+'../search/code'); from hbx import *; import re,collections
D=[json.loads(l) for l in open(F2+'out/stars.jsonl')]; eye=json.load(open(F2+'out/eye_final.json')); key=json.load(open(F2+'second/key.json')); lab={k['id']:l for l,k in key.items() if k['shift']==0}; S2={(r:=json.loads(l))['label']:r for l in open(REL+'out/second_all.jsonl')}
N2=json.load(open(F2+'out/novel2.json')); N3=json.load(open(F2+'out/novel3.json')); RV=json.load(open(F2+'out/rival_status.json')); PX=collections.defaultdict(list); [PX[(a:=json.loads(l))['id']].append(a) for l in open(F2+'out/pixels.jsonl')]
TE={l.split('\t')[0].strip().lstrip('0'):l.split('\t')[1:3] for l in open(F2+'rivals/tess_ebs.tsv') if l[:1].isdigit()}; ij=[l.rstrip('\n').split('\t') for l in open(H0+'paper/lit/ijspeert.tsv') if not l.startswith('#') and l.strip()]; ih=[x.strip() for x in ij[0]]; IJ={r[ih.index('TIC')].strip():r for r in ij[3:]} if 'TIC' in ih else {}
TURN={(r:=json.loads(l))['id']:r for l in open(F2+'out/turn.jsonl')} if os.path.exists(F2+'out/turn.jsonl') else {}
def pos(L):
    c=[(q['d'],np.hypot(q['err'],4.)) for q in L if q['snr']>=3 and q['err']<=12]
    if not c: return 'UNCLEAR'
    off=[d-21>2*s for d,s in c]; return 'ON' if any(d<=21 for d,s in c) and not any(off) else 'OFF' if all(off) else 'UNCLEAR'
def position(i):
    L=PX.get(i)
    if not L or all('fail' in a for a in L): return 'not measured'
    a=pos([q for q in L if not q['point']]); return a if a=='ON' or pos([q for q in L if q['point']])!='ON' else 'ON'
FK={(a:=x)['id']:a for x in json.load(open(F2+'out/fakes.json'))} if os.path.exists(F2+'out/fakes.json') else {}
heat=lambda i: '' if i not in FK else int(np.log((1-FK[i]['heat'])/(1-FK[i]['tide']))*FK[i]['n']/6<9)
out=[]; W={'PULSE AT PREDICTED TIME':'yes','UNCLEAR':'unclear','NO PULSE':'no','PULSE AT OTHER PHASE':'other'}
for o in D:
    i=o['id']; e=eye[i]; s=S2.get(lab[i]); s2=W[s['verdict']] if s else 'not run'; p=position(i); n2,n3=N2[i],N3.get(i,{})
    if e in 'ye': c='C' if s2 in('no','other') else 'pending' if p=='not measured' or s2=='not run' else 'C' if p!='ON' else 'B' if o['edom'] else 'A'
    else: c='C' if e=='m' else 'none'
    v=n3.get('vsx','FAILED'); vt=' ; '.join(v) if isinstance(v,list) else v; rv=RV[i]; hbr=[t for t in rv if re.search('TIER_A|kadlec32|flanagan',t)]; weak=[t for t in rv if t not in hbr]
    known='heartbeat candidate of others' if hbr or ' HB' in vt else 'known variable or eclipsing' if (vt not in('','FAILED') or i=='2077514065208914432' or n2['dr4var'] not in('none','variable, no class','FAILED') or n2['dr4eb']!='none' or n2['dr3var']!='none' or o['tic'] in TE or o['tic'] in IJ) else 'not known to vary'
    t=TURN.get(i,{}); out.append(dict(cls=c,gaia_dr4=i,tic=o['tic'],ra=round(o['ra'],6),dec=round(o['dec'],6),G=o['G'],teff=round(o['teff']),period_d=round(o['P'],6),ecc=o['e'],t_peri_btjd=round(o['T0'],4),w_gaia=round(o['w'],1),dw=o['dw'],K_kms=round(o['K'],2),R1=o['R1'],M1=o['M1'],tide_pp_ppm=round(o['pp']),tide_peri_ppm=round(o['Sp']),expected_ppm=o['Sexp'],sin2i=o['s2i'],z=round(o['z'],2),passages=o['npas'],in_published_selection=o['sel'],eye=e,second_program=s2,position=p,eclipse_ppm=round(o['deep']),ruled_by_eclipses=o['edom'],n_harm=';'.join('%d'%h[1] for h in (o.get('harm') or [])[:3]),harm_ppm=(o.get('harm') or [[0,0,'']])[0][2],fits_heat_without_tide=heat(i),status=known,others=';'.join(rv),vsx=vt,dr4_class=n2['dr4var'],dr3_orbit=n2.get('dr3orb',''),dr3=n2.get('dr3',''),turn_deg_yr=round(t['rate'],3) if 'rate' in t else '',turn_err_formal=round(max(t['rf'],t['rc']),3) if 'rate' in t else '',turn_predicted=round(t['pred'],4) if 'pred' in t else ''))
out.sort(key=lambda r:({'A':0,'pending':1,'B':2,'C':3,'none':4}[r['cls']],-r['z'])); w=csv.DictWriter(open(REL+'out/table_repaired.csv','w'),list(out[0])); w.writeheader(); w.writerows(out)
C=lambda f: dict(collections.Counter(r['cls'] for r in out if f(r))); print('RESULT classes, all',C(lambda r:1)); print('inside the published selection',C(lambda r:r['in_published_selection'])); 
for k in ('not known to vary','known variable or eclipsing','heartbeat candidate of others'): print(k,C(lambda r:r['status']==k))
print('no DR3 orbit',C(lambda r:r['dr3_orbit']=='none'),'| VSX failed',sum('FAILED' in r['vsx'] for r in out),'| P>13 d',C(lambda r:r['period_d']>13))
print('second program, clear stars',collections.Counter(r['second_program'] for r in out if r['eye'] in 'ye'),'doubtful',collections.Counter(r['second_program'] for r in out if r['eye']=='m'),'none',collections.Counter(r['second_program'] for r in out if r['eye']=='n')); sh=[(key[l]['shift'],r) for l,r in S2.items() if key[l]['shift']]; print('shifted copies',len(sh),collections.Counter(W[r['verdict']] for _,r in sh)); print('position',collections.Counter(r['position'] for r in out if r['eye'] in 'ye'),'median offset',np.median([a['d'] for i in PX for a in PX[i] if a['snr']>=3 and a['err']<=12]))
SC=[json.loads(l) for l in open(F2+'out/scramble.jsonl')]
for p,wt in (('a',1050),('b',7216)):
    L=[S.verdict(r) for r in SC if r['pool']==p]; L=[v for v in L if v]; print('scrambled',p,len(L),'pass z>2',sum(v['ok'] and v['wok'] and v['z']>2 for v in L),'z>1.3',sum(v['ok'] and v['wok'] for v in L),'pulse only',sum(v['ok'] for v in L),'pulse only with z>2',sum(v['ok'] and v['z']>2 for v in L))
h=[o for o in D if o.get('harm') and eye[o['id']] in 'ye' and not o['edom']]; print('orbit multiples: clear cases',len(h),'of',sum(eye[o['id']] in 'ye' and not o['edom'] for o in D),'false',sum(sum(o.get('false',[])) for o in D if eye[o['id']] in 'ye' and not o['edom']),'of',sum(len(o.get('false',[])) for o in D if eye[o['id']] in 'ye' and not o['edom']))
print('strongest pulses (class A, peak to peak ppt):',[(r['tic'],round(r['tide_pp_ppm']/1e3,1),r['status'][:9]) for r in sorted([r for r in out if r['cls'] in('A','pending')],key=lambda r:-r['tide_pp_ppm'])[:6]])

print('class A that also fit heat without tide',sum(r['cls'] in('A','pending') and r['fits_heat_without_tide']==1 for r in out),'| A or pending with a tidal shape proven',sum(r['cls'] in('A','pending') and r['fits_heat_without_tide']==0 for r in out))
pend=[r for r in out if r['cls']=='pending' and r['second_program'] in('yes','unclear')]; print('RESULT A so far',sum(r['cls']=='A' for r in out),'; confirmed by the second program, pixels still to come: not eclipse-ruled',sum(not r['ruled_by_eclipses'] for r in pend),', eclipse-ruled',sum(r['ruled_by_eclipses'] for r in pend),'; of all these not known to vary',sum(r['status']=='not known to vary' for r in pend+[q for q in out if q['cls']=='A']),', known variable',sum(r['status'].startswith('known') for r in pend+[q for q in out if q['cls']=='A']),', named by others',sum(r['status'].startswith('heart') for r in pend+[q for q in out if q['cls']=='A']))
