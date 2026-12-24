# tables of version 2 of the paper: one uniform rule for both sets
import sys,os,csv,json,math,collections,glob; H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(H)
J=lambda f: json.load(open(f)); S=J('data/full_samp.json'); T2=J('data/full_two.json'); SW=J('data/full_swap.json'); TW=J('data/full_twin.json'); RC={r['gaia_dr4']:r for r in csv.DictReader(open('check3/reclass_265.csv'))}; K={r['source_id']:r for r in csv.DictReader(open('check3/k1a0_265.csv'))}; M=collections.defaultdict(list)
for r in csv.DictReader(open('check3/mass_265.csv')): M[r['source_id']].append(r)
G={}
for f in('gtest','gtestB','gtestN'): G.update(J(f'data/{f}.json'))
T={}
for s in 'AB':
    for t in J(f'data/test_{s}.json'):
        if t['sid'] not in T or t['sig']>T[t['sid']]['sig']: T[t['sid']]=dict(t,S=s)
D3=collections.defaultdict(list)
for f in('dr3B','dr3N'):
    for s,v in J(f'data/{f}.json').items(): D3[s]+=v
for r in csv.DictReader(open('data/dr3_orb.csv')): D3[r['source_id']].append('DR3 orbit %.0f d'%float(r['period']))
for r in csv.DictReader(open('data/dr3_acc.csv')): D3[r['source_id']].append('DR3 acceleration')
VG={r['source_id']:r for r in csv.DictReader(open(glob.glob('data/riv/vg/x/*/data/census/corrected.csv')[0]))}
NM={}
for f in('simbad16','simbadB19','simbadN'):
    for s,o in J(f'data/{f}.json').items():
        o=[x for x in o if x['dist']<1.5]; 
        if o: NM[s]=' '.join(max(o,key=lambda x:int(x['n'] or 0))['name'].split()).replace('2MASS ','')
NM.update({'2107203009456314496':'KOI-7151','2052469973468984192':'Ross 1063','1463873121044222848':'UCAC4 594-048567','66481837433947392':'V677 Tau','2073705082057954048':'KIC 5032950','3960124193836508288':'J12272628+2446569'})
ORD={k:i for i,k in enumerate(['confirmed','control, passes','motion confirmed, mass at the border','agrees','one difference','undecided','almost surely a pair','contradicted'])}
EX={'2107203009456314496':'agreement seen first by Vander Galien 2026, set aside; eclipse of a neighbour in Kepler lists','1463814468970812032':'weighed by Vander Galien 2026 (58.3); binary in Laos et al. 2020','1464103812327049984':'Gratton et al. 2025','2052469973468984192':'pair of nearly equal stars: Marcussen and Albrecht 2023','1463873121044222848':'double-lined in Kounkel et al. 2021','2052173380209489408':'binary in SIMBAD','66481837433947392':'active spotted star of the Pleiades','3960124193836508288':'binary in SIMBAD (Coma Berenices); DR3 also lists a 4-day velocity orbit, which the APOGEE visits do not show'}
KN={'2688446499898182016':'velocity binary in Price-Whelan et al. 2018','2052951967572505088':'in the APOGEE list of Canas et al. 2023, false positive','2073705082057954048':'in the APOGEE list of Canas et al. 2023','3960124193836508288':'velocity binary, not a member of Coma Berenices (Mermilliod et al. 2009); DR3 orbits of 285 d and 3.9 d; Vander Galien 2026: confirmed, then set aside','840653300307325696':'DR3 orbit 185 d; Vander Galien 2026: confirmed (80.5), The Joker DR17','1463814468970812032':'weighed by Vander Galien 2026 (58.3), The Joker DR17; velocity orbit in Laos et al. 2020'}
flo=lambda x: float(x) if x not in('',None) else float('nan'); MJ=1047.57
def gaiaval(s):
    a=K.get(s,{}).get('gaia_candidate_id',''); a=a if a else (RC[s]['group'] if 'ASOI' in RC[s]['group'] else ''); v=[m for m in M[s] if ('SPECTRO' in m['combination_method'] or 'LIA' in m['combination_method']) and m['m2'] and 'SB1_M1'!=m['combination_method'] and not m['combination_method'].startswith('ECL')]; o=[m for m in M[s] if m['combination_method'].startswith('ORB') and 'LIA' not in m['combination_method']]; lo,hi=(flo(o[0]['m2_lower'])*MJ,flo(o[0]['m2_upper'])*MJ) if o else (float('nan'),)*2
    return a.replace('Gaia-',''),'%.0f (%.0f to %.0f)'%tuple(flo(v[0][k])*MJ for k in('m2','m2_lower','m2_upper')) if v else '',('%.0f'%lo if lo==lo else ''),('%.0f'%hi if hi==hi else ''),('%.0f'%flo(K[s]['m2_dark']) if s in K and K[s]['m2_dark'] else '')
rows=[]
for s,r in RC.items():
    lst='brown dwarf list' if 'BDASOI' in r['group'] else 'planet list' if 'Gaia-ASOI' in r['group'] else 'no list' if r['group'].startswith('rest') else None
    if lst is None or (lst=='no list' and s not in T2): continue
    t=T[s]; a,own,lo,hi,dk=gaiaval(s); vg=VG.get(s); kn=KN.get(s) or '; '.join(x for x in ['; '.join(D3.get(s,[])),EX.get(s,''),('Vander Galien 2026: '+vg['rv_class_corrected']) if vg and 'Vander' not in EX.get(s,'') else ''] if x) or 'nothing found beyond the Gaia DR4 tables'
    d=dict(list=lst,gaia_number=a,name=NM.get(s) or 'J'+r['apogee_id'][2:],gaia=s,apogee=r['apogee_id'],P=T[s]['P'],sig=t['sig'],visits=int(r['visits']),epochs=int(r['epochs']),forecast=t['D'],gaia_own_velocities=own,gaia_low=lo,gaia_high=hi,gaia_dark=dk)
    if s in T2:
        z=S[s]['res'][0]; w=TW[s]; k,n=(w['rk'],w['rn']) if w.get('red') else (w['k'],w['n']); b=S[s]['MK']; m=z['m']; cls='below 75' if m[4]<75 else 'probably below 75' if m[3]<75 else 'border'; d.update(P=z['P'],f=z['f'],sf=z['sf'],f2=T2[s]['f2'],sf2=T2[s]['sf2'],m=m[2],mlo=m[0],mhi=m[4],mhi15=z['m15'][4],M1=S[s]['M1'],swap_pass=SW[s][0],swap_n=SW[s][1],swap=100*SW[s][0]/SW[s][1],swap_err=100*math.sqrt(SW[s][0]+1)/SW[s][1],pair_k=k,pair_n=n,red='red' if w.get('red') else '',snr=w['snr'],cls=cls)
        twin=k/n>.05; ep=d['epochs']
        if s=='2073705082057954048': v,why='almost surely a pair','the lines widen as those of two similar stars must'
        elif not S[s]['line']: v,why='undecided','f is 0.174 above 1, the rule allows 0.171'
        elif t['sig']<5: v,why='undecided','significance of the Gaia orbit only %.1f'%t['sig']
        elif ep<2: v,why='undecided','one epoch'
        elif ep==2: v,why='one difference','' if not twin else 'twin not excluded'
        elif twin: v,why='undecided','twin not excluded'
        elif ep>=5 and d['swap']<=5: v,why=('confirmed' if cls!='border' else 'motion confirmed, mass at the border'),''
        else: v,why='agrees',''
        if s=='1463814468970812032': v='control, passes'
    else:
        d.update(f=flo(r['f_free']),sf=flo(r['sf_free']),m=flo(r['dark_mass_mid']),mlo=flo(r['dark_mass_low95']),mhi=flo(r['dark_mass_high95'])); v='undecided' if r['paper_verdict']=='undecided' else 'contradicted'; why={'yes':'safe','no':r['reason']}.get(r['safe'],''); d['safe']=r['safe']
        if s=='66481837433947392': why='star is active and jumps 1.2 km/s in 3 days; counted as contradicted by the rule, not safe'
        if s=='2391031078485526784': why='three visits, without the first f = 1.07 +- 0.31; not safe'
        if s=='2052469973468984192': why='hangs on one visit; known pair'
    g=G.get(s); d.update(verdict=v,why=why,known_before=kn,gaia_vel=(g or {}).get('v',''),gf=(g or {}).get('f'),gsf=(g or {}).get('sf'),st=t['st']); rows.append(d)
rows.sort(key=lambda r:(['brown dwarf list','planet list','no list'].index(r['list']),ORD[r['verdict']],r['m'])); keys=[]
for r in rows: keys+=[k for k in r if k not in keys]
rd=lambda v: '' if v is None or v!=v else round(v,4) if isinstance(v,float) else v
w=csv.DictWriter(open('release/tables/main_table.csv','w'),fieldnames=keys); w.writeheader(); [w.writerow({k:rd(r.get(k)) for k in keys}) for r in rows]
for l in('brown dwarf list','planet list','no list'): print(l,len([r for r in rows if r['list']==l]),dict(collections.Counter(r['verdict'] for r in rows if r['list']==l)))
def cell(r):
    red='$^r$' if r.get('red') else ''; gv='%.2f$\\pm$%.2f%s'%(r['gf'],r['gsf'],'$^d$' if r['st']=='AstroSpectroSB1' else '') if r['gaia_vel']=='WITNESS' else ''; gm=('v '+r['gaia_own_velocities'].replace(' to ','--')) if r['gaia_own_velocities'] else (r['gaia_dark'] if r['list']=='brown dwarf list' else r['gaia_low']+('--'+r['gaia_high'] if r['gaia_high'] else ''))
    nm=r['name'].replace('UCAC4','U4').replace('UCAC3','U3'); f='%.2f$\\pm$%.2f'%(r['f'],r['sf']) if r['sf']<5 else 'none'
    return [nm]+([r['gaia_number'].split('-')[1]] if r['list']!='no list' else [])+['%.0f'%r['P'],str(r['epochs']),'%.0f (%.0f--%.0f)'%(r['m'],r['mlo'],r['mhi']),gm,f,'%.2f$\\pm$%.2f'%(r['f2'],r['sf2']) if 'f2' in r else '','%.1f'%r['swap'] if 'swap' in r else '','%d/%d%s'%(r['pair_k'],r['pair_n'],red) if 'pair_k' in r else '',gv]
HD={'confirmed':'Confirmed','control, passes':'Control','motion confirmed, mass at the border':'Motion confirmed, mass at the border','agrees':'Agrees','one difference':'One difference (two epochs)','undecided':'Undecided','almost surely a pair':'Almost surely a pair, seen from its lines','contradicted':'Contradicted'}
def tab(fn,sel,nc):
    lab=None
    with open('release/tex/'+fn,'w') as h:
        for r in sel:
            k=(r['list'],r['verdict'])
            if k!=lab: h.write(('\\midrule\n' if lab else '')+'\\multicolumn{%d}{l}{\\textit{%s%s}}\\\\\n'%(nc,('Planet list. ' if r['list']=='planet list' else ''),HD[r['verdict']])); lab=k
            c=cell(r); note={'significance':'$^a$','one epoch':'$^b$','twin not':'$^c$','f is 0.174':'$^e$'}; c[0]+=next((v for a,v in note.items() if r['why'].startswith(a) and r['verdict'] in('undecided','one difference')),''); c[0]+=('$^s$' if r.get('safe')=='yes' else ''); h.write(' & '.join(c)+'\\\\\n')
tab('tab_lists.tex',[r for r in rows if r['list']!='no list'],11); tab('tab_nolist.tex',[r for r in rows if r['list']=='no list'],10)
# split table and the list of all 265
grp=lambda r: 'BD' if 'BDASOI' in r['group'] else 'PL' if 'Gaia-ASOI' in r['group'] else 'NO' if r['group'].startswith('rest') else 'OUT'; C=collections.Counter()
for r in RC.values():
    v='pass' if r['paper_verdict']=='passes' else 'und' if r['paper_verdict']=='undecided' else 'con'; C[(grp(r),v)]+=1; C[(grp(r),'safe')]+=r['safe']=='yes'; C[(grp(r),'n')]+=1
with open('release/tex/tab_split.tex','w') as h:
    for g,l in(('BD',"Gaia's brown dwarf list"),('PL',"Gaia's planet list"),('NO','on no list')): h.write(f"{l} & {C[(g,'n')]} & {C[(g,'pass')]} & {C[(g,'con')]} ({C[(g,'safe')]}) & {C[(g,'und')]}\\\\\n")
    s=lambda v: sum(C[(g,v)] for g in('BD','PL','NO')); h.write(f"\\midrule all & {s('n')} & {s('pass')} & {s('con')} ({s('safe')}) & {s('und')}\\\\\n")
print({k:v for k,v in C.items()}); allr=[]
for r0 in csv.DictReader(open('data/all_265_first.csv' if os.path.exists('data/all_265_first.csv') else 'release/tables/all_265_stars.csv')):
    r=RC[r0['gaia_dr4']]; f,e=float(r0['f']),float(r0['f_error']); r0['f']='' if e>2.3 and abs(f-4)<.01 else '8 or more' if f>=7.99 and e<.005 else r0['f']; r0['f_error']='' if r0['f'] in('','8 or more') else r0['f_error']; g=grp(r)
    allr.append(dict(r0,epochs=r['epochs'],group={'BD':'Gaia brown dwarf list','PL':'Gaia planet list','NO':'no list','OUT':'left out: no astrometric row below 80'}[g],gaia_number=r['group'].replace('Gaia-','') if 'OI' in r['group'] else '',contradiction_safe=r['safe'],why_not_safe=r['reason'],chi2_dark=r['chi2_dark'],chi2_still=r['chi2_still'],mass_low95=r['dark_mass_low95'],mass_mid=r['dark_mass_mid'],mass_high95=r['dark_mass_high95'],double_line_list_2021=r['double_line_list'],gaia_upper_mass=(lambda u: '%.0f'%(max(u)*MJ) if u else '')([flo(m['m2_upper']) for m in M[r0['gaia_dr4']] if m['m2_upper']])))
if not os.path.exists('data/all_265_first.csv'): import shutil; shutil.copy('release/tables/all_265_stars.csv','data/all_265_first.csv')
for r in allr: r.pop('gaia_planet_list',None); r['in_tables_2_3']='yes' if any(x['gaia']==r['gaia_dr4'] for x in rows) else ''; r.pop('in_table_1',None)
w=csv.DictWriter(open('release/tables/all_265_stars.csv','w'),fieldnames=list(allr[0])); w.writeheader(); w.writerows(allr)
I=J('check3/inj.json'); w=csv.writer(open('release/tables/injections.csv','w')); w.writerow(['set_and_gaia_dr4','visits','tries','pass','undecided','contradicted']); tot=collections.Counter()
for k,x in I.items():
  if 'v' in x: c=collections.Counter('pass' if v=='pass' else 'undecided' if v=='undecided' else 'contradicted' for v in x['v']); tot.update(c); w.writerow([k,RC[k[1:]]['visits'],len(x['v']),c['pass'],c['undecided'],c['contradicted']])
print('injections',dict(tot),'contradicted %.2f%%'%(100*tot['contradicted']/sum(tot.values())))
for r in rows: print(r['list'][:5],r['gaia_number'],r['name'],'|',r['verdict'],'|',r['why'][:60],'| %.0f (%.0f-%.0f) ep %d f %.2f swap %s pairs %s'%(r['m'],r['mlo'],r['mhi'],r['epochs'],r['f'],'%.1f'%r['swap'] if 'swap' in r else '-',f"{r['pair_k']}/{r['pair_n']}" if 'pair_k' in r else '-'),r.get('cls',''),'| VG' if 'Vander' in r['known_before'] else '','DR3' if 'DR3' in r['known_before'] else '',r['gaia_vel'][:4])
print('RESULT rel2',len(rows))
