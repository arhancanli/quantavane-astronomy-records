# all numbers of the paper in one place: release/tables/*.csv, tex/tab_main.tex, figures
import sys; sys.path.insert(0,'code'); from np_multi import *
import re,math
C2='check2/'; vj=json.load(open(C2+'vel.json')); sw=json.load(open(C2+'swap.json')); tw=json.load(open(C2+'twin.json')); k1={r['source_id']:r for r in csv.DictReader(open(C2+'gaia_k1a0.csv'))}; SA=json.load(open('data/samp_A.json')); GA=json.load(open('data/gtest.json')); GB=json.load(open('data/gtestB.json')); TB=json.load(open('data/tableB.json')); AB=json.load(open('data/b_all.json')); SBm=json.load(open('data/samp_B.json')); T19=json.load(open('data/tabB19.json')); best={}
for S in 'AB':
    for t in json.load(open(f'data/test_{S}.json')):
        if t['sid'] not in best or t['sig']>best[t['sid']]['sig']: best[t['sid']]=t
ma=collections.defaultdict(list)
for r in csv.DictReader(open('data/el_mass.csv')): ma[r['source_id']].append(r)
for s in T19: ma[s]=T19[s]['mass']
J=lambda x: None if x in(None,'') else float(x)*1047.57
def gaiaval(s,asoi,m2d):
    v=[m for m in ma[s] if 'SPECTRO' in m['combination_method'] or 'LIA' in m['combination_method']]
    v=[m for m in v if m.get('m2')]
    if v: m=v[0]; return 'own velocities: %.0f (%.0f to %.0f)'%(J(m['m2']),J(m['m2_lower']),J(m['m2_upper'])),'weighed'
    if asoi and 'BDASOI' in asoi: return '%s: %.0f'%(asoi.replace('Gaia-',''),float(m2d)),'listed'
    o=[m for m in ma[s] if 'ORBITAL' in m['combination_method']]; m=o[0] if o else {}
    lo,hi=J(m.get('m2_lower')),J(m.get('m2_upper')); q=J(m.get('m2')); t=('%.0f (%.0f to %.0f)'%(q,lo,hi) if q else '%.0f to %.0f'%(lo,hi) if hi else 'above %.0f'%lo if lo else 'none'); return ((asoi.replace('Gaia-','')+': ') if asoi else '')+t,'range'
nmA={'2107203009456314496':'KOI-7151','6737030660529219840':'UCAC4 295-214952','2688446499898182016':'BD+00 4734','1463814468970812032':'UCAC4 591-051095','1424342272115487488':'TYC 3497-315-1','1095314693111048704':'UCAC4 783-020058','3265783734767056640':'UCAC4 448-004274','1464103812327049984':'BD+29 2346','1456486911165988736':'UCAC4 607-048626','2052173380209489408':'TYC 3135-468-1','5280169679163034368':'UCAC3 45-27542','479078523559577216':'UCAC4 769-029924','151308060002171136':'HG 8-6','3133713520479205376':'UCAC4 487-026151'}
rows=[]
for s,n in nmA.items():
    a=SA[s]['res'][0]; b=best[s]; g=GA[s]; x='Gaia-ASOI-03026' if s=='2107203009456314496' else k1.get(s,{}).get('gaia_candidate_id',''); gv,gk=gaiaval(s,x,k1.get(s,{}).get('m2_dark',0) or 0)
    rows.append(dict(set='A',gaia=s,name=n,apogee=SA[s]['ap'],G=b['G'],P=a['P'],sig=b['sig'],visits=SA[s]['n'],epochs=vj[s]['ng'],forecast=b['D'],f=a['f'],sf=a['sf'],f2=vj[s]['f'],sf2=vj[s]['sf'],m=a['m'][2],mlo=a['m'][0],mhi=a['m'][4],m84=a['m'][3],mhi15=vj[s]['m15'][4],M1=a['M1'],swap_pass=sw[s][1][1],swap_n=sw[s][1][0],pair_k=tw[s]['k'],pair_n=tw[s]['n'],gaia_value=gv,gaia_kind=gk,gv=g['v'],gf=g['f'],gsf=g['sf'],st=SA[s]['st'],hot=''))
for s,t in TB.items():
    a=SBm[s]['res'][0]; b=best[s]; g=GB.get(s) or dict(v='MUTE',f=float('nan'),sf=float('nan')); q=(t['M1']/t['M1gaia'])**(2/3); o=AB[s]; gi=t['logg'] and t['logg']<3.6; m=[x*q for x in o['m10']]; m15=[x*q for x in o['m15']]
    if gi:  # giants: 20 percent on the star instead of 10
        c=m[2]; e=lambda x,z: c+np.sign(x-c)*math.hypot(x-c,z*(.133**2-.067**2)**.5*c); m=[e(m[0],2),e(m[1],1),c,e(m[3],1),e(m[4],2)]
    gv,gk=gaiaval(s,t['asoi'],t['m2d'] or 0); red=t['M1']<.4 and [int(x) for x in json.load(open('data/b_twin.json'))[s]['red']]
    rows.append(dict(set='B',gaia=s,name=t['name'].replace('2MASS ',''),apogee=SBm[s]['ap'],G=t['G'],P=a['P'],sig=b['sig'],visits=t['n'],epochs=t['ng'],forecast=t['D'],f=a['f'],sf=a['sf'],f2=o['f'],sf2=o['sf'],m=m[2],mlo=m[0],mhi=m[4],m84=m[3],mhi15=m15[4],M1=t['M1'],swap_pass=t['swap'][0],swap_n=t['swap'][1],pair_k=(red or t['twin'])[0],pair_n=(red or t['twin'])[1],gaia_value=gv,gaia_kind=gk,gv=g['v'],gf=g['f'],gsf=g['sf'],st=t['st'],hot='red' if red else ''))
for r in rows:
    r['swap']=100*r['swap_pass']/max(r['swap_n'],1); r['cls']='below 75' if r['mhi']<75 else 'probably below 75' if r['m84']<75 else 'border'; twin=r['pair_k']/r['pair_n']>.05; own=r['st']=='AstroSpectroSB1'
    if r['sig']<5: v='undecided (Gaia orbit too weak)'
    elif r['epochs']<2: v='undecided (one epoch)'
    elif r['epochs']==2: v='one difference'
    elif r['epochs']>=5 and r['swap']<=5 and not twin: v='CONFIRMED' if r['cls']!='border' else 'motion confirmed, mass at the border'
    elif twin: v='undecided (twin not excluded)'
    else: v='agrees'
    if r['name']=='UCAC4 591-051095': v='CONTROL, passes'
    r['verdict']=v
D3=json.load(open('data/dr3B.json')); KB={'2107203009456314496':'Vander Galien 2026 (agrees, set aside); eclipse of a neighbour in Kepler lists','1463814468970812032':'Vander Galien 2026 (58.3); binary in Laos et al. 2020','5280169679163034368':'Vander Galien 2026 (open)','479078523559577216':'Vander Galien 2026 (open)','1456486911165988736':'Vander Galien 2026 (open)','151308060002171136':'DR3 acceleration; Vander Galien 2026 (open)','1464103812327049984':'DR3 acceleration; Vander Galien 2026 (open); Gratton et al. 2025','2052173380209489408':'binary in SIMBAD','2688446499898182016':'searched by Price-Whelan et al. 2018','1095314693111048704':'DR3 orbit 804 d','1382075670754634240':'Vander Galien 2026 (open)'}
for r in rows: r['known_before']='; '.join(x for x in ['; '.join(D3.get(r['gaia'],[])),KB.get(r['gaia'],'')] if x) or 'nothing found beyond the Gaia DR4 tables'
O={'CONFIRMED':0,'CONTROL, passes':1,'motion confirmed, mass at the border':2,'agrees':3,'one difference':4}; rows.sort(key=lambda r:(O.get(r['verdict'],5),{'below 75':0,'probably below 75':1,'border':2}[r['cls']],r['m']))
w=csv.DictWriter(open('release/tables/main_table.csv','w'),fieldnames=list(rows[0])); w.writeheader(); [w.writerow({k:(round(v,4) if isinstance(v,float) else v) for k,v in r.items()}) for r in rows]
print(collections.Counter(r['verdict'] for r in rows)); print(collections.Counter((r['verdict'],r['cls']) for r in rows if r['verdict'] in('agrees','one difference')))
tx=lambda s: s.replace('_','\\_').replace('BDASOI-','B\\,').replace('own velocities','v').replace(' to ','--').replace('ASOI-','A\\,')
with open('release/tex/tab_main.tex','w') as h:
    lab=None
    for r in rows:
        k=r['verdict'] if not r['verdict'].startswith('undecided') else 'undecided'
        if k!=lab: h.write(('\\midrule\n' if lab else '')+'\\multicolumn{11}{l}{\\textit{'+{'CONFIRMED':'Confirmed: five or more epochs','CONTROL, passes':'Control: weighed before by C.~Vander Galien with the same velocities','motion confirmed, mass at the border':'Motion confirmed, mass at the border with the smallest stars; Gaia had weighed both','agrees':'Agrees: three to five epochs','one difference':'One difference: two epochs','undecided':'Undecided'}[k]+'}}\\\\\n'); lab=k
        note={'undecided (Gaia orbit too weak)':'$^a$','undecided (one epoch)':'$^b$','undecided (twin not excluded)':'$^c$'}.get(r['verdict'],''); gg='' if r['gv']=='MUTE' or not np.isfinite(r['gf']) else '%.2f$\\pm$%.2f%s'%(r['gf'],r['gsf'],'$^d$' if r['st']=='AstroSpectroSB1' else '')
        h.write(' & '.join([r['name'].replace('UCAC4','U4').replace('UCAC3','U3')+note,'%.0f'%r['P'],str(r['epochs']),'%.0f (%.0f--%.0f)'%(r['m'],r['mlo'],r['mhi']),tx(r['gaia_value']),'%.1f'%r['forecast'],'%.2f$\\pm$%.2f'%(r['f'],r['sf']),'%.2f$\\pm$%.2f'%(r['f2'],r['sf2']),'%.1f'%r['swap'],'%d/%d%s'%(r['pair_k'],r['pair_n'],'$^r$' if r['hot'] else ''),gg])+'\\\\\n')
for r in rows: print(r['name'],r['verdict'],r['cls'],'%.0f (%.0f-%.0f)'%(r['m'],r['mlo'],r['mhi']),'|',r['gaia_value'],'| sig %.0f swap %.1f pairs %d/%d'%(r['sig'],r['swap'],r['pair_k'],r['pair_n']),r['gv'])
# BD+29 2346 with program one: APOGEE and SOPHIE, with and without the one ELODIE spectrum
vis,el,Bx=load(); s='1464103812327049984'; t=Bx[s]; v,jd,sg,V=visits(vis,t['ap']); so=soub()['TYC1995-01867-1']; R=[(a,b,c,'A') for a,b,c in zip(jd,V,sg)]; S_=np.array([(x[0],x[1]) for x in so if x[3]=='S']); g=S_[:,0]<2455900
for q in (g,~g): R.append((S_[q,0].mean(),S_[q,1].mean(),.05,'S'))
E_=[(x[0],x[1],.08,'S') for x in so if x[3]=='E']; o={}
for lab,X in (('apogee',R[:-2]),('apogee_sophie',R),('apogee_sophie_elodie',R+E_)):
    z=test(el[(s,t['st'])],np.array([x[0] for x in X]),np.array([x[1] for x in X]),np.array([x[2] for x in X]),[x[3] for x in X],t['M1'],.1*t['M1']); o[lab]={k:(z[k] if k!='m' else list(map(float,z[k]))) for k in('f','sf','gain','opp','chi1','dof','P','sP','m','ess')}; print(lab,'f %.3f+-%.3f gain %.0f P %.0f+-%.0f M %s chi2 %.1f/%d'%(z['f'],z['sf'],z['gain'],z['P'],z['sP'],' '.join('%.0f'%q for q in z['m']),z['chi1'],z['dof']))
json.dump(o,open('release/tables/bd29.json','w'),default=float,indent=1); print('RESULT rel')
