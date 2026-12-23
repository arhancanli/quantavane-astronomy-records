"""Checks the numbers of the paper against the files. Needs only Python 3 itself.   python programs/check_numbers.py"""
import os,re,csv,json,hashlib
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
T=re.sub(r'\s+',' ',open('tex/paper.tex',encoding='utf-8').read()); rd=lambda p: open(p,encoding='utf-8').read()
S=json.loads(rd('third_program/data/seven.json')); O=json.loads(rd('results/orbit_fit.json')); B=list(csv.DictReader(open('tables/bodies.csv'))); Q=list(csv.DictReader(open('tables/rubin_2026.csv'))); F={r[0]:r[1:] for r in csv.reader(open('tables/factors.csv'))}
b,c,d,e,vm=[rd('third_program/logs/%s.log'%k) for k in ('b','c','d','e','vm35')]; L1=rd('first_and_second_program/logs/real.log'); L2=rd('first_and_second_program/logs/prog2a.log'); L3=rd('first_and_second_program/logs/controls.log'); L4=rd('first_and_second_program/logs/prog2b.log'); L5=rd('first_and_second_program/logs/extra.log')
def g(p,s,k=1):
    m=re.search(p,s); assert m,p; return float(m.group(k))
bad=n=0
def ck(text,*pairs):
    """text must stand in the paper; each pair is (number as printed, value from the files)"""
    global bad,n
    if text not in T: bad+=1; print('NOT IN THE TEXT:',text)
    for s,v in pairs:
        n+=1; k=len(s.split('.')[1]) if '.' in s else 0; good=abs(round(v,k)-float(s))<10**-(k+3) and s in text
        if not good: bad+=1; print('DIFFERS: "%s" in "%s", files say %.4f'%(s,text[:70],v))
def yes(what,x):
    global bad,n
    n+=1
    if not x: bad+=1; print('FALSE:',what)
old=[o for o in B if o['group']=='table of 2021']; new=[o for o in B if o['group'].startswith('later')]; side=lambda L: sum(o['on_2021_side']=='yes' for o in L)
yes('ten of eleven on the side',len(old)==11 and side(old)==10); yes('one of seven, 2016 SD106',len(new)==7 and [o['body'] for o in new if o['on_2021_side']=='yes']==['2016 SD106']); yes('selection holds for all later bodies',all(150<float(o['a_au'])<1000 and float(o['q_au'])>42 and float(o['arc_days'])>200 for o in new+old))
yes('side drawn around the ten',min(float(o['varpi_deg']) for o in old if o['on_2021_side']=='yes')>7 and max(float(o['varpi_deg']) for o in old if o['on_2021_side']=='yes')<118.5)
s16,raw,lat,near,s21,pg=[S[k] for k in ('lat_since2016','raw_all','lat_all','lat_near','lat_since2021','place_given')]; ALL=(s16,raw,lat,near,s21)
f=lambda k,j=0: float(F[k][j]); lo,mid,hi=[float(x) for x in re.search(r'surveys drawn again, seven: 5, 50, 95 percent \[ *([\d.]+) +([\d.]+) +([\d.]+)',e).groups()]
ck('by about 10 to 1, with a range of 4 to 20',('10',f('lat-corr, 30-80 au, since 2016')),('4',lo),('20',hi)); ck('90 per cent of the values lie between 4 and 20',('4',lo),('20',hi))
ck('without it the factor is 3',('3',s16['seven_without_DK18'])); ck('falls from 60 to 17 if all finds count alike, and from 10 to 3 with',('60',raw['seven']),('17',raw['seven_without_DK18']),('10',s16['seven']),('3',s16['seven_without_DK18'])); ck('without it the factor is 6',('6',s16['leave_out']['2017 OF201']))
sh=[100*S['strays_'+k]['share95_seven'] for k in ('raw_all','lat_all','lat_since2016')]; ck('up to 67, 74 or 82 per cent',('67',sh[0]),('74',sh[1]),('82',sh[2])); ck('holding up to 67 to 82 per cent',('67',sh[0]),('82',sh[2]))
P=S['pictures'].values(); pa=[p['lat_all'] for p in P]; p6=[p['lat_since2016'] for p in P]; ck('disfavoured only by factors of 2 to 9',('2',min(p6)),('9',max(pa))); ck('by factors of 3 to 9 with all finds corrected for latitude, and 2 to 4 with the searches since 2016',('3',min(pa)),('9',max(pa)),('2',min(p6)),('4',max(p6)))
q=[S['pictures'][k] for k in S['pictures']]; ck('comes up in 0.2 to 0.5 per cent of cases; for the pictures of 2025 in 1 to 9 per cent',('0.2',100*q[0]['as_bad_lat_all']),('0.5',100*q[0]['as_bad_lat_since2016']),('1',100*min(x['as_bad_lat_all'] for x in q[1:])),('9',100*max(x['as_bad_lat_since2016'] for x in q[1:]))); yes('one picture of 2021 and seven of 2025',len(q)==8)
N={int(m[0]):[float(x) for x in m[1:]] for m in re.findall(r'N=(\d+): no cluster, below 1/10 ([\d.]+) below 1/100 ([\d.]+) \| cluster, above 10 ([\d.]+) above 100 ([\d.]+)',c)}; yes('24 bodies: nine of ten at 10 to 1, 16 not enough',min(N[24][0],N[24][2])>=.9 and min(N[16][0],N[16][2])<.9); yes('about 100 without, 32 with a cluster for 100 to 1',.88<=N[96][1]<=.92 and N[64][1]<.88 and N[32][3]>=.9 and N[24][3]<.9)
ck('chance alone gives 1.2 on average, the cluster of 2021 gives 4.1, and with the cluster one or none would occur in 2 per cent',('1.2',s16['chance7']),('4.1',s16['cluster7']),('2',100*s16['few7_cluster'])); ck('give 0.8 to 1.7 by chance and 3.2 to 4.7 with the cluster',('0.8',min(x['chance7'] for x in ALL)),('1.7',max(x['chance7'] for x in ALL)),('3.2',min(x['cluster7'] for x in ALL)),('4.7',max(x['cluster7'] for x in ALL)))
for t,k in (('all finds count alike, as in 2021','raw all finds (BB19 way)'),('all finds, corrected for latitude','latitude-corrected, all'),('finds beyond 50 au, corrected','lat-corr, beyond 50 au'),('finds within 1.5 years of each body, corrected','lat-corr, within 1.5 years'),('finds since 2021, corrected','lat-corr, since 2021'),('place of discovery given, cluster fitted with a map','place of discovery given, cluster fitted with sky coverage'),('place of discovery given, cluster fitted in the same way','place of discovery given, cluster fitted the same way')): v=['%.0f'%f(k,j) for j in range(3)]; ck('%s & %s & %s & %s\\\\'%(t,*v),*[(x,f(k,j)) for j,x in enumerate(v)])
ck('\\textbf{10} & 13 & 6',('10',f('lat-corr, 30-80 au, since 2016')),('13',f('lat-corr, 30-80 au, since 2016',1)),('6',f('lat-corr, 30-80 au, since 2016',2)))
w=lambda k:100*S['effort '+k]['toward_2021_side']; ck('was 33 per cent before August 2021. Since 2016 it was 8 per cent, and since 2021 it was 2 per cent',('33',w('before Aug 2021')),('8',w('since 2016')),('2',w('since 2021')))
m=re.search(r'MAIN +N=8 BF1 ([\d.]+) BF2 ([\d.]+)',L1); ck('gave 115 to 1 (103 with the second program)',('115',1/float(m[2])),('103',1/g(r'RESULT2 BF1 ([\d.]+) BF2 ([\d.]+)',L2,2))); ck('gave 54 in the first version',('54',1/float(m[1]))); ck('gives 75 for the same eight bodies and 60 for the seven',('75',f('raw all finds (BB19 way)',1)),('60',raw['seven'])); ck('the factor of the seven is 5',('5',pg['seven_free'])); ck('with the map (10) and above it without (23), but at 5 if',('10',s16['seven']),('23',pg['seven']),('5',pg['seven_free'])); yes('old bodies give no evidence without a map',g(r'\[c4\]: evidence ([\d.]+) to 1',b)<1)
v7=re.search(r'V7 a below 600 +N=5 BF1 ([\d.]+) BF2 ([\d.]+)',L1); ck('gave 1 to 1 without a map and 8 to 1 with it',('1',1/float(v7[1])),('8',1/float(v7[2])))
st=[S['strays_'+k]['seven'] for k in ('raw_all','lat_all','lat_since2016')]; ck('the factor against is 3 to 7',('3',min(st)),('7',max(st)))
t=[S['test2021_'+k] for k in ('raw_all','lat_all','lat_since2016')]; ck('gives a chance of 1.2 to 4.0 per cent, depending on the witnesses, and 1.4 to 4.7 per cent with',('1.2',100*min(x['all18'] for x in t)),('4.0',100*max(x['all18'] for x in t)),('1.4',100*min(x['all19'] for x in t)),('4.7',100*max(x['all19'] for x in t)))
r=[S['free_cluster_'+k] for k in ('raw_all','lat_all','lat_since2016')]; ck('gives factors between 0.5 and 1.2, where the eleven old bodies alone gave 12 to 29 in favour',('0.5',min(x['all18'] for x in r)),('1.2',max(x['all18'] for x in r)),('12',min(x['old11'] for x in r)),('29',max(x['old11'] for x in r)))
po=[float(x) for x in re.findall(r'perihelion \d+ pole ([\d.]+)',b)][:3]; ck('the factor against is 2 to 5 (for the eight), and old and new poles differ with a chance of 9 per cent',('2',min(po)),('5',max(po)),('9',100*g(r'poles, labels exchanged: difference [\d.]+, chance ([\d.]+)',d)))
ck('comes out as 0.4 per cent',('0.4',100*g(r'raw, all finds \| 11 old ([\d.]+)',d))); yes('first program, same test',.3<100*g(r"'varpi': ([\d.]+)",L3)<.5); ck('2.1 standard deviations at 46 degrees',('2.1',g(r'at discovery: Z=([\d.]+)',L3)),('46',g(r'at discovery: Z=[\d.]+ dir=(\d+)',L3))); ck('In 120 artificial surveys',('120',g(r'artificial surveys (\d+)',L4))); ck('more than 10 to 1 in 0.8 per cent',('0.8',100*g(r'none BF2 .*?>10 ([\d.]+)',L4))); ck('with $k$ about 1.8',('1.8',g(r'\[1\]: evidence .*?mean k ([\d.]+)',b)))
s1={'20'+x[2:]:10**float(re.search(re.escape(x)+r' +\S+ +\S+ +\S+ \| +\S+ \| +\S+ +(\S+)',L1)[1]) for x in [o['body'] for o in new]}; yes('first and third program agree within 20 per cent',all(abs(s1[k]/raw['singles'][k]-1)<.2 for k in s1)); s2={o['body']:g(o['body'].replace(' ','')+r' varpi \d+ node \d+ BF1 [\d.]+ BF2 ([\d.]+)',L2) for o in new}; yes('second and third program agree within 20 per cent',all(abs(s2[k]/raw['singles'][k]-1)<.2 for k in s2))
ck('($a=262$\\,au, $q=45.0$\\,au)',('262',g(r'2019\) obs .*? a (\d+) q',vm)),('45.0',g(r'2019\) obs .*? q ([\d.]+)',vm)))
X=[O[k] for k in ('2026 BT17','2026 DE92','2026 HZ21')]; ck('The 36, 78 and 35 positions span 11, 20 and 12 years and fit within 0.08 to 0.11 arcsec',*[(a,x['observations']) for a,x in zip(('36','78','35'),X)],*[(a,x['arc_years']) for a,x in zip(('11','20','12'),X)],('0.08',min(x['rms_arcsec'] for x in X)),('0.11',max(x['rms_arcsec'] for x in X)+1e-9))
la=[x['season_left_out: month, positions, median miss in arcsec, varpi without it'][-1] for x in X]; yes('last season is 2026',all(x[0].startswith('2026') for x in la)); ck('to 0.1 to 0.3 arcsec (median)',('0.1',min(x[2] for x in la)),('0.3',max(x[2] for x in la))); yes('none of the three on the side',not any(7<=x['varpi'][0]<=118.6 for x in X)); yes('the three pass the selection',all(150<x['a'][0]<1000 and x['q'][0]>42 for x in X))
da=S['drawn_again']['ten']; ck('ten bodies would give 61 to 1 against (27 to 117) for the searches since 2016, 27 with the finds within 1.5 years of each body, and 11 with',('61',s16['ten']),('27',da[0]),('117',da[2]),('27',near['ten']),('11',s21['ten'])); ck('without 2026~HZ21 the first two become 19 and 10',('19',s16['ten_without_HZ21']),('10',near['ten_without_HZ21']))
R8=S['rubin8']; ck('where chance gives 0.5, because Rubin looked elsewhere, and the cluster 2.6',('0.5',R8['chance']),('2.6',R8['cluster'])); yes('none of the eight on the side',R8['on_side']==0 and len(Q)==8); yes('second seasons',min(x['season_2027_from'] for x in Q)>='2026-12-15' and max(x['season_2027_from'] for x in Q)<='2027-03-16' and max(x['opposition_2027'] for x in Q)<'2027-07')
# tables of the paper against the csv files
for p,L,k,nd in (('tex/tab_bodies.tex',{o['body']:o for o in B},('a_au','q_au','incl_deg','node_deg','varpi_deg'),(0,1,1,0,0)),('tex/tab_rubin.tex',{o['body']:o for o in Q},('arc_days','observations','a_au','q_au','varpi_deg'),(0,0,0,1,0))):
    for l in rd(p).split('\n'):
        if not l.startswith('20'): continue
        x=[re.sub(r'\\textbf\{(.*?)\}',r'\1',u).strip(' \\') for u in l.split('&')]; o=L[x[0].replace('~',' ')]; got=[x[1],x[3],x[4],x[5],x[6]] if 'bodies' in p else x[1:6]
        for u,h,z in zip(got,k,nd):
            v=o.get({'a_au':'a_own_fit_au','q_au':'q_own_fit_au','node_deg':'node_own_fit_deg','varpi_deg':'varpi_own_fit_deg'}.get(h,'')) if 'bodies' in p else ''; n+=1; v=float(v or o[h])
            if abs(float(u)-v)>.5*10**-z+1e-6: bad+=1; print('TABLE DIFFERS',p,x[0],h,u,v)
h=lambda p: hashlib.sha256(open(p,'rb').read()).hexdigest(); fr=dict((l.split()[1],l.split()[0]) for l in rd('first_and_second_program/FROZEN.txt').split('\n') if len(l.split())==2); yes('rule and frozen programs unchanged',len(fr)>=4 and all(h('first_and_second_program/'+k)==v for k,v in fr.items() if os.path.exists('first_and_second_program/'+k)) and h('first_and_second_program/RULE.md').startswith('27f37d2f4a5524ee'))
print('RESULT %d checks, %d wrong'%(n,bad))
raise SystemExit(1 if bad else 0)
