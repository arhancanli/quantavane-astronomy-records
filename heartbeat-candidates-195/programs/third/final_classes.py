import csv,json,collections,zipfile,io
O='./check/'; H=O+'../search/'
F={r['id']:r for r in csv.DictReader(open(O+'out/fakes_ref.csv'))}; T={r['gaia_dr4']:r for r in csv.DictReader(open(H+'table.csv'))}; rc={r['id']:r for r in csv.DictReader(open(O+'out/recount.csv'))}; S5={r['id']:r for r in map(json.loads,open(O+'out/second5.jsonl')) if not r['control']}; TEO={o['id']:o for o in json.load(open(O+'out/teo.json'))}; SI=json.load(open(O+'out/simbad_types.json'))
PUB={'412014494':'published heartbeat star: Uronen et al. 2024, MNRAS 532, 4304 (HD 181793)'}; NOTE={'344718513':"observers' note of 2016 (K2, possible heartbeat binary); Kadlec 30 Nov",'80282325':"observers' note of 17 Nov 2026 (heartbeat binary suggested)"}
KNOWN={'35655828':'EBLM eclipsing binary, TESS EB list','272597266':'SIMBAD type delta Scuti','349891348':'EMONT list of eclipsing binaries, 7 Dec 2026','156678143':"TOI-7519, eclipsing binary in observers' notes",'297153209':"TOI-5954, eclipse-like events in observers' notes",'357538688':"TOI-3044, eclipsing binary in observers' notes",'262781201':"TOI-6096, binary in observers' notes"}
W={'PULSE AT PREDICTED TIME':'yes','UNCLEAR':'unclear'}; out=[]
for i,t in T.items():
    g=F[i]; r=rc[i]; c0=t['cls']; sec=t['second_program']; why=[]; tic=t['tic']
    if sec=='not run' and i in S5: sec=W[S5[i]['verdict']]; why.append('second program run by the third program: '+sec)
    c=c0; z=float(t['z']); look2=r['eye2']; me=g['look']
    if c0 in('A','pending') and not(t['ruled_by_eclipses']=='True') or c0=='pending':
        base='B' if t['ruled_by_eclipses']=='True' else 'A'; c=base
        if sec!='yes': c='C'; why.append('second program does not agree ('+sec+'); class A of version 3 asks both')
        if t['position']!='ON': c='C'; why.append('position '+t['position'])
        elif r['pos_plain']=='OFF': c='C'; why.append('position clearly outside before, inside after the motion correction: contradiction')
        if g['ref_verdict']!='YES': c='C'; why.append('third program program: '+g['ref_verdict'])
        if z>=5 and me!='y': c='C'; why.append('no clear picture without a model (only the failed look 1 called it clear)')
        elif me=='n': c='C'; why.append('nothing comes back in the third program picture, against look 2')
        if c0!='B' and float(g['wave_D'])-float(g['D'])>20: c='C'; why.append('plain waves at P and P/2 fit much better than a pulse (2 ln L +%.0f): decided after the numbers were seen'%(float(g['wave_D'])-float(g['D'])))
    elif c0=='B':
        if g['ref_verdict']!='YES': c='C'; why.append('third program program: '+g['ref_verdict'])
        elif me=='n': c='C'; why.append('not clear in a picture without a model')
        elif sec!='yes': why.append('second program '+sec+' (allowed in B, mark it)')
    heat=t['fits_heat_without_tide']; low=float(t['sin2i'])<.25; dh=float(g['tide_minus_heat']); mk=[]
    if c in 'A':
        if heat=='1': mk.append('h1')
        if dh<=9: mk.append('h2')
        if low: mk.append('d')
        if me=='m': mk.append('w')
        if float(g['wave_D'])-float(g['D'])>9: mk.append('s')
    st=t['status']; src=t['others']
    if tic in PUB: st='published heartbeat star'; src=PUB[tic]
    elif tic in NOTE: st='heartbeat candidate of others'; src=(NOTE[tic]+'; '+src).strip('; ')
    elif tic in KNOWN and st=='not known to vary': st='known variable or eclipsing' if tic!='262781201' else st; src=(KNOWN[tic]+'; '+src).strip('; ')
    if st!=t['status']: why.append('status was: '+t['status'])
    teo=TEO.get(i,{}); tl=teo.get('first') or []; th=teo.get('h',[0]); 
    out.append(dict(gaia_dr4=i,tic=tic,class_lane=c0,class_final=c,changed='yes' if c!=c0 else '',reasons='; '.join(why),marks=' '.join(mk),status_final=st,source_or_list=src,period_d=t['period_d'],ecc=t['ecc'],G=t['G'],teff=t['teff'],tide_pp_ppm=t['tide_pp_ppm'],z=t['z'],sin2i=t['sin2i'],referee_verdict=g['ref_verdict'],referee_D=g['D'],referee_look=me,tide_minus_heat=g['tide_minus_heat'],fits_heat_lane=heat,tide_shown_by_both='1' if (heat=='0' and dh>9 and not low) else '0',multiple_both=th[1] if th[0] and th[1] in tl else '',gaia_dr4_variable_without_type='1' if t['dr4_class']=='variable, no class' else '',simbad=(SI.get(i) or ['','','',''])[0],simbad_type=(SI.get(i) or ['','','',''])[1]))
o={'A':0,'B':1,'C':2,'none':3}; out.sort(key=lambda r:(o[r['class_final']],-float(r['z']))); w=csv.DictWriter(open(O+'final_classes.csv','w'),list(out[0])); w.writeheader(); w.writerows(out)
C=collections.Counter; print('final',C(r['class_final'] for r in out),'moves',C((r['class_lane'],r['class_final']) for r in out if r['changed'])); A=[r for r in out if r['class_final']=='A']; B=[r for r in out if r['class_final']=='B']
print('why A left:',C(x.split(' (')[0][:70] for r in out if r['class_lane']=='A' and r['class_final']=='C' for x in r['reasons'].split('; ') if 'status' not in x and 'class A of' not in x))
for n,L in (('A',A),('B',B)): print(n,'status',C(r['status_final'] for r in L))
print('A marks',C(m for r in A for m in r['marks'].split()),'tide by both and direction measurable',sum(r['tide_shown_by_both']=='1' for r in A),'neither test (h1 and h2)',sum('h1' in r['marks'] and 'h2' in r['marks'] for r in A),'h1 or h2',sum('h' in r['marks'] for r in A)); N=[r for r in A if r['status_final'] in('not known to vary','known variable or eclipsing')]; print('A new as heartbeat',len(N),'of them with tide by both',sum(r['tide_shown_by_both']=='1' for r in N),'not known to vary',sum(r['status_final']=='not known to vary' for r in N)); NB=[r for r in B if r['status_final'] in('not known to vary','known variable or eclipsing')]; print('B new',len(NB))
print('A named by others:',[(r['tic'],r['status_final'][:9],r['source_or_list'][:60]) for r in A if r['status_final'].startswith(('heart','publ'))]); print('Kadlec with other verdict, in A new:',[(r['tic'],r['source_or_list']) for r in N if 'kadlec' in r['source_or_list']])
import statistics as s; print('A P',min(float(r['period_d']) for r in A),max(float(r['period_d']) for r in A),'e',min(float(r['ecc']) for r in A),max(float(r['ecc']) for r in A),'G',min(float(r['G']) for r in A),max(float(r['G']) for r in A),'pp ppm',min(int(r['tide_pp_ppm']) for r in A),s.median(int(r['tide_pp_ppm']) for r in A),max(int(r['tide_pp_ppm']) for r in A)); print('multiples by both in A',[(r['tic'],r['multiple_both']) for r in A if r['multiple_both']]); print('no DR3 orbit in A',sum(T[r['gaia_dr4']]['dr3_orbit']=='none' for r in A),'inside selection',sum(T[r['gaia_dr4']]['in_published_selection']=='1' for r in A)); print('sample of 40: stay in A',sum(r['class_final']=='A' for r in out if r['gaia_dr4'] in json.load(open(O+'out/sample.json'))['A']))
print('strongest',[(r['tic'],r['tide_pp_ppm'],r['status_final'][:12],r['marks']) for r in sorted(A,key=lambda r:-int(r['tide_pp_ppm']))[:8]])

print('A: Gaia DR4 variable without type',sum(r['gaia_dr4_variable_without_type']=='1' for r in A),'of them in not known to vary',sum(r['gaia_dr4_variable_without_type']=='1' and r['status_final']=='not known to vary' for r in A))
V=list(csv.DictReader(open(H+'out/verdicts.csv'))); fa={r['gaia_dr4'] for r in A}
print('pass and A per 1000 places:',[(a,sum(v['cls']=='pass' and a<=int(v['rank'])<a+1000 for v in V),sum(v['id'] in fa and a<=int(v['rank'])<a+1000 for v in V)) for a in range(0,8400,1000)])
print('new A with a tide by both and not known to vary',sum(r['tide_shown_by_both']=='1' and r['status_final']=='not known to vary' for r in A)); print('C final reasons first C',C(r['class_lane'] for r in out if r['class_final']=='C')); print('d or h stars',sum(bool(set(r['marks'].split())&{'h1','h2','d'}) for r in A))
print('C: named by others',C(r['status_final'] for r in out if r['class_final']=='C'))
