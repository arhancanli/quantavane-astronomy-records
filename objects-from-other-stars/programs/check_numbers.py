"""Checks the numbers of the paper against the files, and computes the main table again from the reach alone (tables/reach.csv).
Needs only Python 3 itself.   python programs/check_numbers.py"""
import os,re,csv,json,math,hashlib
from statistics import NormalDist
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); rd=lambda p:open(p,encoding='utf-8').read(); T=re.sub(r'\s+',' ',rd('tex/paper.tex')); C=lambda p:list(csv.DictReader(open('tables/'+p,encoding='utf-8')))
M,V,R,A,S=[C(x+'.csv') for x in ('main','versions','reach','asteroids','surveys_2023')]; K=json.loads(rd('tables/facts.json')); bad=n=0
def ck(text,*pairs):
    "text must stand in the paper; each pair is (number as printed, value from the files)"
    global bad,n
    if text not in T: bad+=1; print('NOT IN THE TEXT:',text)
    for s,v in pairs:
        n+=1; v=float(v); k=len(s.split('.')[1]) if '.' in s else 0
        if abs(v-float(s))>.5000001*10**-k or s not in text: bad+=1; print('DIFFERS: "%s" in "%s", files say %.5g'%(s,text[:70],v))
def yes(what,x):
    global bad,n
    n+=1
    if not x: bad+=1; print('FALSE:',what)
# ---------- 1. the main table once more, from the reach alone
H=[float(r['H']) for r in R]; Y=[float(r['reach_main']) for r in R]; Q=(2.5,2.8,3.,3.5,4.); PRINT=dict(zip(Q,(514,244,168,87.1,58.6)))
def reach(h):
    i=0
    while i<len(H)-2 and h>H[i+1]: i+=1
    a,b=math.log10(Y[i]),math.log10(Y[i+1]); return 10**(a+(b-a)*(h-H[i])/(H[i+1]-H[i]))
def expected(q,hmin=5.25,dens=.1,step=.02):   # H_r 5 to 23, V = r + 0.25
    a=(q-1)/5; s=0.; m=int(round((23.25-hmin)/step))
    step=(23.25-hmin)/m
    for i in range(m): h=hmin+(i+.5)*step; s+=dens*a*math.log(10)*10**(a*(h-22.25))*reach(h)*step
    return s
Z=[(math.exp(math.log(1.65)*(i*.02-7)),.02*NormalDist().pdf(i*.02-7)) for i in range(701)]   # the error of the reach, integrated over 7 sigma
def chance(x,k): return sum(w*sum(math.exp(-x*z)*(x*z)**j/math.factorial(j) for j in range(k+1)) for z,w in Z)
def limit(x):
    lo,hi=1e-3,50.
    for _ in range(50):
        mid=(lo+hi)/2; lo,hi=(mid,hi) if chance(x*mid,0)>.05 else (lo,mid)
    return .1*lo
near=lambda a,b,t=.02:abs(a/b-1)<t; again={}
for q,r in zip(Q,M):
    x,x2,x8=expected(q),expected(q,17.),expected(q,19.); l=limit(x); again[q]=(x,chance(x,0),chance(x,2),l)
    for nm,a,b in (('expected',x,r['expected']),('none',chance(x,0),r['none']),('two',chance(x,2),r['two_or_fewer']),('above 2 km active',x2,r['expected_active_above_2km']),('its chance',chance(x2,0),r['none_active_above_2km']),('above 0.8 km active',x8,r['expected_active_above_08km']),('its chance',chance(x8,0),r['none_active_above_08km']),('limit',l,r['limit95']),('Rubin',l*PRINT[q],r['rubin_limit'])): yes('computed again, q %.1f, %s: %.4g against %s'%(q,nm,a,b),near(a,float(b),.03))
lo,hi=3.,4.
for _ in range(30): mid=(lo+hi)/2; lo,hi=(mid,hi) if chance(expected(mid,step=.05),0)<.05 else (lo,mid)
ck('In the main version slopes flatter than $q=3.43$ are excluded',('3.43',lo)); ck('At 95 per cent this excludes slopes flatter than 3.4.',('3.4',lo))
# ---------- 2. text against files
m=lambda k:[float(r[k]) for r in M]; z=lambda s,v:list(zip(s.split(),v)); E8,TW,OT=[[r for r in V if r['group']==g] for g in ('single','two','other')]; vf=lambda k,G=None:[float(r[k]) for r in (E8 if G is None else G)]; ev=E8+TW+OT
ck('Then 19, 9.6, 6.7, 3.5 and 2.5 finds were expected',*z('19 9.6 6.7 3.5 2.5',m('expected'))); ck('the chance of finding none is 0.0001, 0.003, 0.010, 0.058 and 0.12',*z('0.0001 0.003 0.010 0.058 0.12',m('none')))
ck('found 6.7 inert objects since 1I, with a range of 4.1 to 11, and found none; the chance is 0.010',('6.7',m('expected')[2]),('4.1',m('low')[2]),('11',m('high')[2]),('0.010',m('none')[2]))
yes('eight, four and three versions',(len(E8),len(TW),len(OT))==(8,4,3)); yes('q = 3 excluded in all eight',max(vf('none_inert_q3'))<.05); yes('q = 2.8 and 2.5 excluded everywhere',max(vf('none_inert_q2.8',ev)+vf('none_inert_q2.5',ev))<.05); yes('q = 3 allowed in some pairs',max(vf('none_inert_q3',TW))>.05)
ck('with chances from 0.006 to 0.046 at $q=3$; the limit lies between 3.02 and 3.81',('0.006',min(vf('none_inert_q3'))),('0.046',max(vf('none_inert_q3'))),('3.02',min(vf('slope_limit_none_inert'))),('3.81',max(vf('slope_limit_none_inert')))); ck('the limit moves between 3.0 and 3.8, and with two unfavourable changes together it can fall to 2.9',('3.0',min(vf('slope_limit_none_inert'))),('3.8',max(vf('slope_limit_none_inert'))),('2.9',min(vf('slope_limit_none_inert',TW))))
ck('the chance at $q=3$ is 0.034 to 0.080 and the limit falls to between 2.89 and 3.09',('0.034',min(vf('none_inert_q3',TW))),('0.080',max(vf('none_inert_q3',TW))),('2.89',min(vf('slope_limit_none_inert',TW))),('3.09',max(vf('slope_limit_none_inert',TW)))); ck('is excluded in every version}, with a chance of at most 0.032',('0.032',max(vf('none_inert_q2.8',ev))))
ck('At $q=3.5$ six of the eight versions allow the law, and all allow $q=4$'); yes('six allow 3.5',sum(x>.05 for x in vf('none_inert_q3.5'))==6); yes('all allow 4',min(vf('none_inert_q4'))>.05); ck('(2.9 to 3.8, depending on the version)',('2.9',min(vf('slope_limit_none_inert',ev))),('3.8',max(vf('slope_limit_none_inert',ev))))
s=vf('slope_limit_all_finds'); ck('Over the eight versions the limit lies between 2.60 and 2.95',('2.60',min(s)),('2.95',max(s))); ck('only slopes flatter than 2.6 to 2.95 are excluded',('2.6',min(s)),('2.95',max(s))); ck('$q=2.5$ (0.002) and 2.8 (0.038) are excluded in the main version and $q=3$ (0.10) is not',*z('0.002 0.038 0.10',m('two_or_fewer')))
ck('68 per cent of the expected finds are larger than about 2\\,km, at $q=3$ it is 38 per cent',('68',100*K['share_above_2km'][0]),('38',100*K['share_above_2km'][2])); ck('no slope is excluded: the chance is 0.11 to 0.18',('0.11',min(m('none_active_above_08km'))),('0.18',max(m('none_active_above_08km'))))
F=json.loads(rd('third_program/data/final.json')); ck('the limit in the main version drops to $q=3.12$',('3.12',F['main']['cross17'][0]))
ck("the reach since 1I is only 4.5 cubic au. A density of 0.2 predicts 0.9 more finds, and the chance of none is 0.40",('4.5',K['reach_at_1I']),('0.9',.2*K['reach_at_1I']),('0.40',K['chance_none_at_02'])); L=K['limits_none_with1I_any']; ck('the density limits rise by about 20 per cent',('20',100*(L[2][1]/L[2][0]-1)))
o1,o2,o3=OT; ck('they find 275 of the 398 asteroids. Then 4.7 inert objects are expected at $q=3$, the chance of none is 0.028 and the limit lies at 3.15',('275',K['finds_constant_07']),('4.7',o1['expected_q3']),('0.028',o1['none_inert_q3']),('3.15',o1['slope_limit_none_inert'])); c=K['constants']; d=K['visits']; x=K['finds_by_multiplier']
ck('0.02 for ATLAS and 0.19 for Catalina, so that a real visit counts as 2.4 and 23 visits',('0.02',c[0]),('0.19',c[1]),('2.4',c[0]*K['multiplier']),('23',c[1]*K['multiplier'])); ck('of route 2 is 123 and',('123',K['multiplier'])); ck('a multiplier of 10 gives 303 asteroids, 123 gives the real 398, and 1000 gives 468',('303',x['10.0']),('398',x['122.9']),('468',x['1000.0']))
ls=K['last_seen']; ck('For 3,077 near-Earth asteroids, 1,904 of these last nights'); yes('3,077 and 1,904',ls['numbered']==3077 and ls['nights']==1904); ck('0.36 if the fast ones are used, 0.25 with all. For $q=3$ this gives 6.4 and 5.1 expected finds and chances of 0.012 and 0.023 for none',('0.36',ls['f']['fast']),('0.25',ls['f']['all']),('6.4',o2['expected_q3']),('5.1',o3['expected_q3']),('0.012',o2['none_inert_q3']),('0.023',o3['none_inert_q3'])); ck('The main version gives 6.7.',('6.7',m('expected')[2]))
t=K['three_objects']; a,b=t['fast'],t['all']; ck('the sums are 0.27, 0.52 and 1.9, together 2.7',*z('0.27 0.52 1.9',a['at_find']),('2.7',sum(a['at_find']))); ck('should reach 2.2 on average, and 68 per cent of such trios lie between 0.9 and 3.4',('2.2',sum(a['expected'])),('0.9',a['range68'][0]),('3.4',a['range68'][1])); ck('could collect only 0.39',('0.39',a['whole'][0])); ck('With 0.25 the sum is 1.9, where 2.0 is expected',('1.9',sum(b['at_find'])),('2.0',sum(b['expected']))); yes('a factor of two to three',1.9<t['f_range'][1]/t['f_best_cut']<3 and 1.9<t['f_best_cut']/t['f_range'][0]<3); yes('mean of a cut exponential',all(abs(1-w*math.exp(-w)/(1-math.exp(-w))-e)<1e-6 for w,e in zip(a['whole'],a['expected'])))
rec=rd('separate_check/log/iso.log'); q_=[float(x) for x in re.findall(r'ratio ([\d.]+)',rec)]; yes('days in sight agree within 3 per cent',len(q_)==5 and max(abs(x-1) for x in q_)<.031); mw=rd('separate_check/log/versions.log'); yes('Milky Way chance 0.015',re.search(r'lane main, Milky Way and slow ones 0\.3 +\|[^|]*\| ([\d. e-]+)\|',mw).group(1).split()[2]=='0.015'); th=rd('separate_check/log/three.log'); ck('gives 3I a summed chance of 9.3 before its find',('9.3',re.findall(r'lane fast_19-22 +summed chance to the find ([\d.]+)',th)[2])); nb=[float(re.findall(r'lane %s +summed chance to the find ([\d.]+)'%k,th)[2]) for k in ('fast_20-23','fast_22-25')]; ck('its neighbours give 0.3',('0.3',nb[0]),('0.3',nb[1])); yes('one in 10,000',.5<math.exp(-9.33)*1e4<1.5)
fl=[{float(a):float(b) for a,b in re.findall(r'([\d.]+): (?:np\.float64\()?([\d.]+)',l.split('fit on H')[1].split('{')[1])} for l in rd('third_program/log/fit_full.log').split('\n') if l.startswith('E1f reach')]; sp=lambda h:max(d[h] for d in fl)/min(d[h] for d in fl); yes('six fits',len(fl)==6); ck('differs by a factor of up to 2.5 at $H=12$ and 2 at $H=17$',('2.5',sp(12.)),('2',sp(17.)))
bt={float(a):float(b) for a,b in re.findall(r'([\d.]+): ([\d.]+)',re.search(r'reach left, lane_fast \| both at 0\.3 (\{.*?\})',mw).group(1))}; ck('the reach falls by about 9 per cent for $H=16$ and fainter, by 19 per cent at $H=12$',('9',100*(1-sum(v for h,v in bt.items() if h>=16)/sum(h>=16 for h in bt))),('19',100*(1-bt[12.]))); ck('the chance at $q=3$ becomes 0.015')
N=C('rubin_without_size_law.csv'); ck('leaves Rubin at most 14 in ten years. With the reach from last-seen dates it is 12, with our reach divided by 1.7 it is 24',*[(p_,max(float(r[k]) for r in N)) for p_,k in (('14','main'),('12','last_seen'),('24','reach_divided_by_1.7'))]); yes('sizes 12 to 24',min(float(r['H']) for r in N)==12 and max(float(r['H']) for r in N)==24)
g={(r['survey'],r['constant_set_by'][:5]):r for r in S}; a1,a2,c1,c2=g['ATLAS','finds'],g['ATLAS','total'],g['Catalina','finds'],g['Catalina','total']
ck('ATLAS alone should have been first to find 0.9 to 1.8 inert objects since 1I, and Catalina 2.2 to 5.5',('0.9',a1['interstellar_since_1I_q3']),('1.8',a2['interstellar_since_1I_q3']),('2.2',c1['interstellar_since_1I_q3']),('5.5',c2['interstellar_since_1I_q3'])); ck('first to find 47 asteroids with $H<22$ in 2023 and Catalina 287, where JPL credits them with 18 and 98',('47',a2['calculated_H_below_22']),('287',c2['calculated_H_below_22']),('18',a2['real_H_below_22']),('98',c2['real_H_below_22']))
cn={x['name']:dict(x['data']) for x in json.loads(rd('third_program/data/cneos_140.json'))[1]}; yes('JPL credits',cn['ATLAS'][2023]==18 and cn['Catalina'][2023]==98)
h={int(r['H_from']):r for r in A}; o=[float(h[k]['ratio_before_repair_fit22to28']) for k in (19,20,21,22)]; ck('predicted 1.9 to 2.5 times too many finds',('1.9',min(o)),('2.5',max(o))); ck('0.52, 0.85, 0.88 and 1.34 at $H$ from 19 to 23',*z('0.52 0.85 0.88 1.34',[h[k]['ratio_fast_fit22to28'] for k in (19,20,21,22)]))
ck('47 per cent move fast relative to the Earth ($U>0.6$), but only 9 per cent',('47',100*float(h[19]['share_fast_real'])),('9',100*float(h[24]['share_fast_real']))); ck('the share is 36 and 32 per cent',('36',100*float(h[19]['share_fast_simulated'])),('32',100*float(h[24]['share_fast_simulated']))); ck('are the real 398 of 2023',('398',sum(int(h[k]['real_2023']) for k in (19,20,21))))
ck('The two routes differ by at most 17 per cent',('17',100*max(max(float(r['route1'])/float(r['route2']),float(r['route2'])/float(r['route1']))-1 for r in M))); ck('all fits scatter by a factor of 1.24',('1.24',K['rms_of_fits'])); ck('corresponds to a reach of 96 cubic au for three surveys. Ours for all surveys is 164. Catalina and Pan-STARRS made 65 per cent of the finds of large asteroids in 2005 to 2012, which leaves 107, larger by a factor of 1.1',('96',math.log(10)/.024),('164',K['engelhardt_window'][0]),('65',100*K['engelhardt_share']),('107',K['engelhardt_window'][0]*K['engelhardt_share']),('1.1',K['engelhardt_window'][0]*K['engelhardt_share']/(math.log(10)/.024))); ck('divide our reach by the full 1.7',('1.7',K['engelhardt_window'][0]/(math.log(10)/.024)))
cor={float(r['H']):float(r['closure_fitted_over_true']) for r in R}; ck('It came back within 14 per cent for $H$ from 12 to 20 and at 1I\'s size, and 24 per cent too high at $H=21$',('14',100*max(abs(cor[k]-1) for k in (12,14,16,17,18,19,20,22.1))),('24',100*(cor[21]-1)))
ck('5,335 near-Earth asteroids'); yes('5,335',K['asteroids_used']==5335); ck('at 412 places 10 degrees apart: 221,853 exposures'); yes('places and exposures',K['places']==412 and K['exposures']==221853 and '221,853 real exposures' in T)
ck('21 per cent of the expected finds are brighter than $H=12$',('21',100*K['share_brighter_than_H12'][0])); ck('At $q=3$ it is 5 per cent',('5',100*K['share_brighter_than_H12'][2]))
ck('Rubin finds at most 9.9, 9.5, 9.5, 9.3 and 8.9 inert objects',*z('9.9 9.5 9.5 9.3 8.9',m('rubin_limit'))); al=[x for q in ('2.5','2.8','3','3.5','4') for x in vf('rubin_limit_q'+q)]; a2=[x for q in ('2.5','2.8','3','3.5','4') for x in vf('rubin_limit_q'+q,TW)]; ck('Over the eight versions the limits run from 6.5 to 17, with two changes together up to 23',('6.5',min(al)),('17',max(al)),('23',max(a2))); ck('at most about 10 inert finds in ten years (6.5 to 17 with one change, up to 23 with two), where its flattest law gives 51',('10',max(m('rubin_limit'))),('51',51.4)); ck('For $q=3.5$ and 4 the printed 8.7 and 5.9',('8.7',8.71),('5.9',5.86)); ck('514, 244, 168, 87.1 and 58.6'); ck('or 14 to 123 with a density of 0.24',('14',.24*58.6),('123',.24*514))
a=rd('first_and_second_program/results/answer.txt'); w=[float(re.search(r'q %.1f: from H 5: ([\d.]+)'%q,a).group(1)) for q in Q]; b0=rd('first_and_second_program/check2/data/fold.log'); b0=[float(x) for x in re.findall(r'q [\d.]+: expected ([\d.]+)',b0.split('REFEREE composite sizes from H 5')[1])[:5]]; ck('expected 26 to 5.6 finds for $q$ from 2.5 to 4',('26',w[0]),('5.6',w[4])); ck('expected 12.7 to 3.5, but held the mistake',('12.7',b0[0]),('3.5',b0[4])); ck('we now have 19 to 2.5',('19',m('expected')[0]),('2.5',m('expected')[4])); k3=re.search(r'K3 .*?mine (\{.*?\}) printed (\{.*?\})',a); mi,pr=[[float(x) for x in re.findall(r': ([\d.]+)',k3.group(i))] for i in (1,2)]; ck('gives 3 to 32 per cent more',('3',100*min(x/y-1 for x,y in zip(mi,pr))),('32',100*max(x/y-1 for x,y in zip(mi,pr)))); ck('with the larger error of 2.04',('2.04',F['frozen']['err']))
j=json.loads(rd('third_program/data/jpl_unbound_20261224.json'))['data']; yes('seven orbits above 1.02, three far above 1',len(j)==7 and sorted(x[0].strip()[-20:] for x in j if float(x[1])>1.15).__len__()==3)
# ---------- 3. tables of the paper and rules
q=lambda x:float(x.replace('$<$','').replace('\\\\',''))
for l,r in zip(rd('tex/tab_main.tex').strip().split('\n'),M):
    c=[x.strip() for x in l.split('&')]; yes('table 1 row '+c[0],near(q(c[2]),float(r['none']),.6 if float(r['none'])<.005 else .06) and abs(q(c[8])-float(r['limit95']))<.00051 and abs(q(c[9])-float(r['rubin_limit']))<.051 and abs(q(c[7])-float(r['two_or_fewer']))<.0051)
vt=[l for l in rd('tex/tab_versions.tex').strip().split('\n') if 'multicolumn' not in l]; yes('table 2 has every version',len(vt)==len(V))
for l,r in zip(vt,V):
    c=[x.strip() for x in l.split('&')]; yes('table 2 row '+c[0],abs(q(c[1])-float(r['expected_q3']))<.051 and all(abs(q(c[i+2])-float(r['none_inert_q'+k]))<.0051 for i,k in enumerate(('2.5','2.8','3','3.5','4'))) and abs(q(c[7])-float(r['slope_limit_none_inert']))<.0051 and abs(q(c[8])-float(r['slope_limit_all_finds']))<.0051 and abs(q(c[9])-float(r['rubin_limit_q3']))<.51)
for f in ('RULE','RULE2'):
    t=rd('rules/%s.md'%f); parts=t.split('## Amendment'); s=parts[0]; got=[hashlib.sha256(s.encode()).hexdigest()]
    for p in parts[1:]: s+='## Amendment'+p; got.append(hashlib.sha256(s.encode()).hexdigest())
    listed=re.findall(r'^([0-9a-f]{64})',rd('rules/%s.sha256'%f),re.M); yes(f+': the hash of every stage of the rule stands in its list',got==listed); yes(f+' hash in the text',got[-1][:16] in T)
print('%d checks, %d problems'%(n,bad)); print('main table computed again from the reach: '+'; '.join('q %.1f: %.1f expected, none %.2g, two or fewer %.2g, limit %.3f'%(k,*x) for k,x in again.items()))
raise SystemExit(bool(bad))
