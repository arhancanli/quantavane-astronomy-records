"""makes the tables of the release from the result files of the search and of the check (sources outside this folder are only read)"""
import csv,json,collections,re,os,sys,shutil,math,numpy as np
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; H=os.path.dirname(R.rstrip('/'))+'/'; O=H+'check/'; L=H+'search/'; OUT=R+'release/'; sys.path[:0]=[O+'code',H+'code']; sys.dont_write_bytecode=True; import refgp as G; from judge import judge
rd=lambda p:list(csv.DictReader(open(p))); jl=lambda p:[json.loads(l) for l in open(p)]
def wr(p,rows,cols=None):
    os.makedirs(os.path.dirname(OUT+p),exist_ok=True); cols=cols or list(rows[0]); w=csv.DictWriter(open(OUT+p,'w',newline=''),cols,lineterminator='\n'); w.writeheader(); w.writerows(rows); print(p,len(rows))
F=rd(O+'final_classes.csv'); T={r['gaia_dr4']:r for r in rd(R+'out/table_repaired.csv')}; T0={r['gaia_dr4']:r for r in rd(L+'table.csv')}; D={d['id']:d for d in jl(L+'out/stars.jsonl')}; rc={r['id']:r for r in rd(O+'out/recount.csv')}; fk={r['id']:r for r in rd(O+'out/fakes_ref.csv')}; Q={r['source_id']:r for r in rd(H+'data/ranked.csv')}
sec={r['label']:r for r in jl(R+'out/second_all.jsonl')}; key=json.load(open(L+'second/key.json')); W={'PULSE AT PREDICTED TIME':'yes','UNCLEAR':'unclear','NO PULSE':'no','PULSE AT OTHER PHASE':'other phase'}; s2={k['id']:W[sec[l]['verdict']] for l,k in key.items() if k['shift']==0}; assert len(s2)==399
N2=json.load(open(L+'out/novel2.json')); TE={l.split('\t')[0].strip().lstrip('0') for l in open(L+'rivals/tess_ebs.tsv') if l[:1].isdigit()}; ij=[l.rstrip('\n').split('\t') for l in open(H+'paper/lit/ijspeert.tsv') if not l.startswith('#') and l.strip()]; IJ={r[[x.strip() for x in ij[0]].index('TIC')].strip() for r in ij[3:]}; hits=json.load(open(R+'out/rival_hits.json')) if os.path.exists(R+'out/rival_hits.json') else None
KAD={'TIER_A_LOCALISED':'candidate (tier A)','TIER_B_AMBIGUOUS_VARIABLE':'ambiguous variable (tier B)','REJECT_EDGE_GAP':'rejected, edge or gap','ECLIPSE_AT_PERIASTRON':'eclipse at periastron'}
OGLE={'125340462':'OGLE-GD-ECL-038098 (eclipsing, non-contact)'}
ELB={'117296072','273724854','260407924','331167433','359480060','343654244','440104355','411829454','208748097','433417026','261266883'}   # eclipses measured in TESS light curves by Elbehidy, Zenodo 25501288, 21 December 2026 (file test510_results.jsonl)
GV={r['tic']:r['ground_velocities'] for r in csv.DictReader(open(OUT+'results/ground_stars_256.csv')) if r['list']=='this paper'}
MEAN='The survey could not separate the two stars; its velocity is their mean and does not test the orbit.'
REM={'81755546':'Two good LAMOST nights agree with the Gaia orbit, a change of 50 km/s.',
'117771474':'Three APOGEE velocities of 2011 and 2012 lie 10 to 20 km/s above the Gaia orbit and do not show its motion. The lines are very broad. Either a third star or a wrong size of the orbit is possible; the pulse in the light does come at the Gaia period. A spectrum is needed.',
'39832354':'Two usable velocities from the ground fit the orbit, but also many others; two more are flagged as unsure. The orbit is not tested by them. The shape of the tide is less certain: light and heat of the companion may be part of the pulse.',
'396021058':'Two stars of almost equal brightness; APOGEE could not separate them, its velocities cannot test the orbit. The orbit gives each star at least 2.2 solar masses, so we see it nearly from the side; the tidal fit alone asks for about 33 degrees, so heating must be part of the pulse.',
'233728101':'APOGEE shows the lines of two almost equal stars, moving apart around the centre velocity of the Gaia orbit.',
'310782830':'Two LAMOST nights lie about 10 km/s above the Gaia orbit, which could be a third star; the change along the orbit is not tested.',
'160859192':MEAN,'97400184':MEAN,
'160809775':'Its only spectrum from the ground is spoiled and was set aside by hand; it says nothing.',
'368638883':'One RAVE night of 2008 fits the orbit badly; one night decides nothing.'}
rows=[]
for f in F:
    i=f['gaia_dr4']; t=T[i]; d=D[i]; k=fk[i]; q=Q[i]; tic=f['tic']; src=f['source_or_list']; kad=re.search(r'kadlec433:(\w+)',src or t['others'] or ''); kad=kad[1] if kad else ''
    kad='' if not kad else KAD.get(kad,kad.lower().replace('_',' ')); kad+=', confirmed in two sectors' if 'kadlec32:confirmed' in (src+t['others']) else ''
    st=f['status_final']; known=[]
    v=t['vsx']; near=''
    if v and v!='FAILED':
        p=[x.strip() for x in v.split('|')]
        if len(p)>1: known.append(f"VSX: {p[1] or 'no type'} ({p[0]})"); mg=re.sub(r'[^0-9.]','',p[-1]); near='1' if mg and float(mg)-float(t['G'])>3 else ''
        else: known.append('VSX: '+v)
    if t['dr4_class'] not in('none','variable, no class','','FAILED'): known.append('Gaia DR4 class '+t['dr4_class'])
    for a,b in (('EBLM','EBLM project: eclipsing binary'),('delta Scuti','SIMBAD: delta Scuti'),('EMONT','EMONT list: eclipsing binary'),('TOI-','public observers\' notes: '+re.sub(r"; kadlec.*| in observers' notes",'',src))):
        if a in src: known.append(b)
    if tic in OGLE: known.append(OGLE[tic]); st='known variable or eclipsing' if st=='not known to vary' else st
    n2=N2[i]
    if n2['dr4eb']!='none': known.append('in the Gaia DR4 table of eclipsing binaries')
    if n2['dr3var'] not in('none','FAILED'): known.append('Gaia DR3 class '+n2['dr3var'])
    if tic in TE: known.append('TESS eclipsing binary list')
    if tic in IJ: known.append('IJspeert et al. 2021 (eclipsing)')
    if i=='2077514065208914432': known.append('Kepler eclipsing binary KIC 6292398')
    if tic in ELB: known.append('eclipses measured by Elbehidy 2026'); st='known variable or eclipsing' if st=='not known to vary' else st
    if tic=='1966659741': known.append('inner pair of a candidate triple star (Kadlec, Zenodo 25488115); not listed as variable')
    if st=='known variable or eclipsing' and not known: known.append('?'); print('NO SOURCE',tic)
    status={'not known to vary':'new','known variable or eclipsing':'known variable','heartbeat candidate of others':'candidate of others','published heartbeat star':'published heartbeat star'}[st]; hb=[]
    if status=='published heartbeat star': hb.append('Uronen et al. 2024')
    if 'flanagan22' in src: hb.append('Flanagan 2026b')
    if kad.startswith('candidate'): hb.append('Kadlec 2026')
    if '2016' in src: hb.append("public observers' notes, 2016 (possible heartbeat binary)")
    if '17 Nov 2026' in src: hb.append("public observers' notes, 17 November 2026")
    if status in('candidate of others','published heartbeat star') and not hb: hb.append(src)
    m=set(f['marks'].split()); c=f['class_final']; motion=int(rc[i]['pos']=='ON' and rc[i]['pos_plain']!='ON')
    mk=[a for a,b in (('h1','h1' in m),('h2','h2' in m),('d','d' in m),('w','w' in m),('s','s' in m),('m',motion),('g',f['gaia_dr4_variable_without_type']=='1'),('p',bool(f['multiple_both']))) if b] if c=='A' else []
    out=dict(gaia_dr4=i,tic=tic,name=' '.join(f['simbad'].split()),ra_deg='%.6f'%d['ra'],dec_deg='%.6f'%d['dec'],G=t['G'],class_=c,status=status,strength='plain' if d['z']>=5 else 'weak',tide_shown_by_both='yes' if f['tide_shown_by_both']=='1' else 'no',marks=' '.join(mk),ground_velocities=GV[tic] if c=='A' else 'not compared',remark=REM.get(tic,''),heartbeat_source='; '.join(hb),known_as='; '.join(known),vsx_entry_is_fainter_neighbour=near,kadlec_2026=kad,
      period_d='%.6f'%d['P'],period_gaia_d='%.6f'%d['P_gaia'],period_gaia_err_d='%.2g'%d['P_e'],ecc=t['ecc'],ecc_err='%.4f'%d['e_e'],t_closest_btjd=t['t_peri_btjd'],omega_gaia_deg=t['w_gaia'],omega_light_minus_gaia_deg=t['dw'],K_kms=t['K_kms'],orbit_type=d['type'],gaia_dr3_orbit=t['dr3_orbit'],teff_K=t['teff'],R1_rsun=t['R1'],M1_msun=t['M1'],
      pulse_peak_to_peak_ppm=t['tide_pp_ppm'],pulse_expected_ppm=t['expected_ppm'],sin2i_light=t['sin2i'],strength_z=t['z'],passages=t['passages'],second_program=s2[i],third_program=f['referee_verdict'],third_program_D=f['referee_D'],blind_look_1=rc[i]['eye1'],blind_look_2=rc[i]['eye2'],blind_look_3=f['referee_look'],position={'ON':'on the star','OFF':'off the star','UNCLEAR':'unclear'}.get(rc[i]['pos'],'not measured'),position_only_after_motion_correction='yes' if motion else 'no',eclipse_depth_ppm=round(d['deep']) if d['ecl'] else '',ruled_by_eclipses='yes' if d['edom'] else 'no',tide_minus_heat=f['tide_minus_heat'],heat_fits_as_well_first_program={'1':'yes','0':'no'}.get(f['fits_heat_lane'],''),pulsation_multiple=f['multiple_both'],gaia_variable_without_type='yes' if f['gaia_dr4_variable_without_type']=='1' else 'no',class_before_the_check=f['class_lane'],reasons=f['reasons'])
    rows.append(out)
cols=list(rows[0]); fix=lambda r:{('class' if k=='class_' else k):v for k,v in r.items()}; rows=[fix(r) for r in rows]; cols=list(rows[0])
for r in rows: r['reasons']=re.sub(r'second program run by the third program: ','second program, run later: ',r['reasons']).replace('third program program','third program').replace('the third program picture','the third look').replace('class A of version 3 asks both','class A asks for a yes').replace('status was: ','status changed from: ')
rows.sort(key=lambda r:({'A':0,'B':1,'C':2,'none':3}[r['class']],-float(r['strength_z']))); C=collections.Counter; A=[r for r in rows if r['class']=='A']
wr('candidates_195.csv',A); wr('all_399_passing.csv',rows)
print(C(r['class'] for r in rows),C(r['status'] for r in A),C(r['strength'] for r in A),C(r['tide_shown_by_both'] for r in A),C(m for r in A for m in r['marks'].split()),'neigh',[r['tic'] for r in A if r['vsx_entry_is_fainter_neighbour']],'no known_as text',[r['tic'] for r in rows if 'see README' in r['known_as']],'hb',[(r['tic'],r['heartbeat_source'],r['kadlec_2026']) for r in A if r['heartbeat_source']],'kad other',[(r['tic'],r['status'],r['kadlec_2026']) for r in A if r['kadlec_2026'] and not r['heartbeat_source']])
print('strength, four named',[(r['tic'],r['strength'],r['strength_z']) for r in rows if r['tic'] in('257572784','147351080','233728101','239129029')]); print('eclipses A',sum(r['eclipse_depth_ppm']!='' for r in A))
# results of all tests
V=rd(L+'out/verdicts.csv'); X=[dict(gaia_dr4=v['id'],tic=v['tic'],place=v['rank'],result={'pass':'pass','loose':'pass only with z above 1.3','pulse':'pulse, direction does not fit','none':'no','nodata':'no data'}[v['cls']],G=v['G'],period_d=v['P'],ecc=v['e'],expected_ppm=v['S_pred'],flux={'p':'corrected','s':'simple'}.get(v['nm'],''),z=v['z'],sin2i_light=v['s2i'],omega_light_minus_gaia_deg=v['dw'],passages=v['npas'],sectors=v['prov']) for v in V]; wr('results/tested_8393.csv',X)

import summary as S1; S1.Q.update(Q); SC=jl(L+'out/scramble.jsonl'); X=[]
def cls(v): return 'no data' if v is None else 'pass' if v['ok'] and v['wok'] and v['z']>2 else 'pass only with z above 1.3' if v['ok'] and v['wok'] else 'pulse, direction does not fit' if v['ok'] else 'no'
for r in SC: v=S1.verdict(r); X.append(dict(gaia_dr4=r['id'],orbit_of=r['orbit_of'],pool={'a':'star with a pulse at its own orbit','b':'star without one, drawn at random'}[r['pool']],result=cls(v),z=round(v['z'],3) if v else '',omega_light_minus_gaia_deg=v['dw'] if v else ''))
wr('results/scrambled_700.csv',X)
wr('results/second_program_459.csv',[dict(label=l,gaia_dr4=k['id'],time_moved_by_periods=k['shift'],verdict=W[sec[l]['verdict']],note=sec[l]['note'],pulse_ppm=round(sec[l]['amp'],1) if sec[l].get('amp') is not None else '',run='later (the blind list was five rows short)' if l in('N455','N456','N457','N458','N459') else 'blind') for l,k in key.items()])
RA=jl(O+'out/runall.jsonl'); X=[]; KL=json.load(open(O+'out/key_look.json')); MK=open(O+'out/marks.txt').read().strip(); lk={(KL[str(n)][0],KL[str(n)][2]):m for n,m in enumerate(MK,1)}
for r in RA:
    v,k,s=judge(r); p=r.get(k) or {}; X.append(dict(gaia_dr4=r['id'],orbit={'T':'true','H':'own orbit, time moved','X':'orbit of another star'}[r['k']],time_moved_by_periods=round(r['shift'],4),orbit_of=r['orbit'],verdict=v,flux={'c':'corrected','s':'simple'}.get(k,''),D=p.get('D',''),largest_null_D=max(p['pmax'],p['nmax']) if p else '',light_and_heat_D=p.get('heat','') if r['k']=='T' else '',angle_light_minus_gaia_deg=p.get('dw',''),pulse_ppm=p.get('pp',''),look_3=lk.get((r['k'],r['id']),'')))
wr('results/third_program_1197.csv',X)
X=[]; nm={'pass':'star that passes','scr_top':'scrambled','scr':'scrambled','known':'published heartbeat star','repeat':'repeat','ours':'star of the first paper','T':'star that passes','H':'own orbit, time moved','X':'orbit of another star'}
for look,kf,vf in ((1,'key.json','verdicts.txt'),(2,'key2.json','verdicts2.txt')):
    K=json.load(open(L+'pages/'+kf)); v=''.join(open(L+'pages/'+vf).read().split()); assert len(v)==len(K),(look,len(v),len(K)); X+=[dict(look=look,panel=n,kind=nm[K[str(n)][0]],gaia_dr4=K[str(n)][1],mark=c) for n,c in enumerate(v,1)]
assert len(MK)==len(KL); X+=[dict(look=3,panel=n,kind=nm[KL[str(n)][0]],gaia_dr4=KL[str(n)][2],mark=c) for n,c in enumerate(MK,1)]; wr('results/looks.csv',X)
P=jl(L+'out/pixels.jsonl'); wr('results/positions.csv',[dict(gaia_dr4=p['id'],sector=p.get('sec',''),pixels={'tpf':'pixel file','cube':'cut-out'}.get(p.get('kind'),p.get('kind','')),motion_correction='yes' if p.get('point') else 'no',signal_to_noise=p.get('snr',''),offset_arcsec=p.get('d',''),offset_err_arcsec=p.get('err',''),failed='yes' if 'fail' in p else '') for p in P])
pu=json.load(open(R+'out/purity.json')); fa=[r for r in RA if r['k']!='T' and judge(r)[0]=='YES']; assert len(fa)==len(pu['false'])==29; wr('results/false_passes_29.csv',[dict(gaia_dr4=r['id'],orbit={'H':'own orbit, time moved','X':'orbit of another star'}[r['k']],first_program_z=b[2],first_program_passes='yes' if b[-1] else 'no') for r,b in zip(fa,pu['false'])]); json.dump(dict(comment='32 stars with sin2i of 0.25 or more whose light asks for an angle more than 45 degrees away from the angle of Gaia, put through the third program with the angle of the light',confirmed_and_stands_without_eclipse_times=pu['counts']['sin2i>=.25 | stands without conjunctions'],rests_on_eclipse_times=pu['counts']['sin2i>=.25 | rests on eclipse times'],not_confirmed=pu['counts']['sin2i>=.25 | not confirmed']),open(OUT+'results/wrong_direction.json','w'),indent=1)
# folded light curves: a straight line off each stretch of data, medians in 50 steps of phase per passage and over passages; no model is used
B=np.linspace(-.5,.5,51); X=[]
for r in A:
    i=r['gaia_dr4']; k='c' if fk[i]['flux']=='c' else 's'; P_,T_=float(r['period_d']),float(r['t_closest_btjd']); Y=[]
    for t,y,_ in G.read(f"{L}second/lc/{i}.npz",k,P_,6):
        w=np.ones(len(t),bool)
        for _ in range(3): c=np.polyfit(t[w]-t[0],y[w],1); e=y-np.polyval(c,t-t[0]); w=np.abs(e)<5*1.4826*np.median(np.abs(e))+1e-9
        Y.append(np.c_[t,e])
    Y=np.concatenate(Y); x=(Y[:,0]-T_)/P_; cy=np.floor(x+.5); b=np.clip(np.digitize(x-cy,B)-1,0,49); M=[]
    for u in np.unique(cy): z=cy==u; M.append([np.median(Y[z&(b==j),1]) if (z&(b==j)).any() else np.nan for j in range(50)])
    M=np.array(M)*1e6; n=np.isfinite(M).sum(0)
    for j in range(50):
        m=M[np.isfinite(M[:,j]),j]; X.append(dict(gaia_dr4=i,tic=r['tic'],phase='%.2f'%(B[j]+.01),flux_ppm='%.0f'%np.median(m) if len(m) else '',scatter_ppm='%.0f'%(1.4826*np.median(np.abs(m-np.median(m)))) if len(m)>1 else '',passages=int(n[j])))
wr('folded_195.csv',X); print('stars folded',len({x['gaia_dr4'] for x in X}),'empty bins',sum(x['flux_ppm']=='' for x in X),'size',os.path.getsize(OUT+'folded_195.csv')); TE_=json.load(open(O+'out/teo.json')); wr('results/multiples.csv',[dict(gaia_dr4=o['id'],tic=o['tic'],third_program_multiple=o['h'][1] if o['h'][0] else '',height_over_background=o['h'][0] or '',amplitude_ppm=o['h'][2] if o['h'][0] else '',first_program_multiples=' '.join('%d'%x for x in o['first']),false_multiples_third=len(o['false']),shifted_combs_third=5) for o in TE_])
wr('results/first_paper_96.csv',[dict(gaia_dr4=r['gaia_dr4_source_id'],tic=r['tic'],class_=r['class']) for r in rd('./first_paper/heartbeat-stars/catalogue.csv')]); assert not {r['gaia_dr4'] for r in rows}&{r['gaia_dr4'] for r in rd(OUT+'results/first_paper_96.csv')}
wr('results/other_causes_399.csv',[dict(gaia_dr4=i,tic=k['tic'],D=k['D'],light_and_heat_D=k['heat_D'],waves_at_P_and_half_P_D=k['wave_D'],half_period_D=k['half_D'],double_period_D=k['double_D'],spots_at_pseudosynchronous_period_D=k['spots_D'],without_eclipse_times_D=k['cut_D'],without_eclipse_times_largest_other_phase_D=k['cut_pmax']) for i,k in fk.items()])
print('RESULT build')
