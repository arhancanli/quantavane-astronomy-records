"""Compares the numbers of the paper with the logs and tables. Plain: python check_numbers.py (standard library only).
Each line: a piece of the text that must stand in paper/paper.tex, and the same number worked out from the files."""
import csv,os,re,sys,json
H=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'); rd=lambda p: open(os.path.join(H,p),encoding='utf-8').read()
T=re.sub(r'\s+',' ',rd('paper/paper.tex')); lg={}
def g(f,pat,k=1):
    if f not in lg: lg[f]=rd('logs/'+f+'.log')
    m=re.search(pat,lg[f]); 
    if not m: raise SystemExit('pattern not found in %s: %s'%(f,pat))
    return float(m.group(k))
pc=lambda x,d=1: ('%.*f'%(d,100*x)).rstrip('0').rstrip('.') if d else '%.0f'%(100*x)
r1=lambda pat,k=1: g('third_run1',pat+r'.*?95% ([\d.]+)',k); r2=lambda pat: g('third_run2',pat+r'.*?95% ([\d.]+)')
P=list(csv.DictReader(open(H+'/data/planets.csv'))); cool=[p for p in P if p['group']=='cool']; hot=[p for p in P if p['group']=='control']; yes=lambda k:sum(p[k]=='yes' for p in cool)
B=list(csv.DictReader(open(H+'/data/shape_test.csv'))); L=[r for r in csv.DictReader(open(H+'/data/limits_by_ring_size.csv'))]; lim=lambda e,k: next(float(r[k]) for r in L if abs(float(r['outer_edge'])-e)<1e-6)
a,b,c=g('first_control',r'95% upper limit ([\d.]+)'),g('second_control',r'95% upper limit ([\d.]+)'),r2('A Saturn copy')
toi=lambda lo,hi,s=None: sum(1 for r in csv.DictReader(open(H+'/data/tess_candidates.csv')) if r['pl_rade'] and r['pl_orbper'] and lo<=float(r['pl_rade'])/11.209<hi and float(r['pl_orbper'])>15 and (s is None or r['tfopwg_disp'] in s))
los=lambda k: g('third_run2',r'\{0: [\d.]+.*?'+k+r': ([\d.]+)'); big=lambda k: g('third_run2',r'loses +'+k+r'% of all with apparent radius over 1\.4 RJ.*?limit ([\d.]+)')
thr=lambda t: g('third_run2',r'threshold '+t+r' sigma.*?classical 95% limit ([\d.]+)'); eff=lambda t: g('third_run2',r'threshold '+t+r' sigma.*?effective planets ([\d.]+)')
K=list(csv.DictReader(open(H+'/data/checked_values.csv'))); kv=lambda n: next(r for r in K if r['name']==n)
dd=[float(p['limit_without']) for p in cool]; top=max(cool,key=lambda p:float(p['offset_sigma'])); g3=lambda k:g('gaia_toi6806',k)
C=[
('the 60 known transiting',len(cool)==60),('the 52 giants with periods of 1 to 10 days',len(hot)==52 and all(1<float(p['period_d'])<=10 for p in hot)),
('periods above 15 days',min(float(p['period_d']) for p in cool)>15),('0.3 to 13 Jupiter masses',min(float(p['mass_MJ']) for p in cool)>=.3 and max(float(p['mass_MJ']) for p in cool)<=13),
('Of 106 planets in the mass range, 60 remain',g('first_size',r'0\.3-13 MJ: (\d+)')==106),
('Three programs give %s, %s and %s per cent'%(pc(a),pc(b),pc(c)),1),('program 1 / 2 / 3 & %s / %s / %s'%(pc(a),pc(b),pc(c)),1),('the 95 per cent limit is %s per cent (program 3), %s (program 1) and %s (program 2)'%(pc(c),pc(a),pc(b)),1),
('the ring adds 0.32 to the logarithm',round(g('third_where',r'ring model ([\d.]+)'),2)==.32),('or 38 per cent to the radius',round(100*(2.718281828**g('third_where',r'ring model ([\d.]+)')-1))==38),
('In 120 artificial samples',len(re.findall(r'40 of 40',rd('logs/first_size.log')))==3),
('move the 99 per cent limit from 10 to 98 per cent',round(100*g('third_run2',r'A Saturn copy.*?99% ([\d.]+)'))==10 and round(100*g('third_run1',r'1 Saturn copy.*?99% ([\d.]+)'))==98),('about 2 per cent of the probability',g('third_run1',r'1 Saturn copy.*?f>0\.5 (\S+)')==.02),('it carries 40 per cent',g('third_run1',r'5 age and metal.*?f>0\.5 (\S+)')==.4),('the 15 Kepler and K2 planets taken alone prefer it',g('third_run1',r'9b Kepler and K2 alone.*?best ([\d.]+)')==1),
(r'probability $2\times10^{-12}$',g('third_run2',r'A Saturn copy.*?f>0\.5 (\S+)')==2e-12),('larger by only 1.5 per cent',g('third_run1',r'against the control relation: mean ([\d.]+)')==.015),
('none$^a$ & %s / %s'%(pc(r1('4 Thorngren')),pc(r1('4b same'))),1),('radius errors at least 5 per cent$^a$ & %s'%pc(r1('8 radius errors')),1),('without Kepler and K2$^a$ & %s'%pc(r1('9 without')),1),
('no planet above 2 / 2.5 / 3 sigma$^b$ & %.1f / %s / %s'%(100*thr('2.0'),pc(thr('2.5')),pc(thr('3.0'))),1),('count as %.0f, %.0f and %.0f'%(eff('2.0'),eff('2.5'),eff('3.0')),1),
('period above 30 / 50 / 100 days & %s / %s / %s'%(pc(r1('10 P > 30')),pc(r1('10 P > 50')),pc(r1('10 P > 100'),0)),1),
('all directions & %s'%pc(r2('F all directions')),1),(r'tilt of 20 to $45^\circ$ & %s'%pc(r2('F tilt 20-45')),1),(r'tilt of $26.7^\circ$, as Saturn & %s'%pc(r2('F tilt exactly')),1),(r'tilt of $10^\circ$ & %s'%pc(r2('F tilt 10 deg'),0),1),
('all 60 planets & %s'%pc(r2(r'B Saturn zones cut at the Roche edge, matter 2\.5'),0),1),('35 planets that keep a tilt & %s'%pc(g('third_run2',r'matter 2\.5, all 60.*?\n.*?1e\+05 \(n=35\).*?95% ([\d.]+)'),0),yes('tilt_lasts')==35),
('13 with tilt and room for the full ring & %s'%pc(r2(r'B full Saturn copy only where possible: matter 2\.5, Q/k2 1e\+05'),0),sum(p['tilt_lasts']=='yes' and p['full_ring_possible']=='yes' for p in cool)==13),
('for 18 of the 60',yes('full_ring_possible')==18),('25 / 50 / 75 per cent of all & %s / %s / %s'%(pc(los('0.25')),pc(los('0.5')),pc(los('0.75'),0)),1),('50 / 75 / 100 per cent of those above 1.4 \\RJ & %s / %s / %s'%(pc(big('50')),pc(big('75')),pc(big('100'))),1),
('the limit stays between %s and %s per cent'%(pc(min(dd)),pc(max(dd))),1),('%s sigma above the relation; the odds for a ring are %.1f'%('%.1f'%float(top['offset_sigma']),float(top['ring_odds'])),top['name']=='Kepler-87 b'),
('out to 1.75 planet radii the limit is %s per cent, for one that blocks half the light %s per cent, and for one that blocks 30 per cent %s per cent'%(pc(lim(1.75,'const1.0'),0),pc(lim(1.75,'const0.5'),0),pc(lim(1.75,'const0.3'),0)),1),
('temperatures of 302 to 963~K',min(int(p['black_ring_K']) for p in cool)==302 and max(int(p['black_ring_K']) for p in cool)==963),('this edge lies at 1.95 planet radii in the middle',g('third_run2',r'matter 2\.5 g/cm3: median ([\d.]+)')==1.95),('for the six stars without a known age',sum(p['star_age_Gyr']=='' for p in cool)==6),
('has %d objects with periods above 15 days and 1.3 to 2.0'%toi(1.3,2.0),toi(1.3,2.0,('CP','KP'))==3),('and %d are undecided'%toi(1.3,2.0,('PC',)),1),('%d of %d are confirmed'%(toi(.7,1.3,('CP','KP')),toi(.7,1.3)),1),
('period of the transits, 23.248 days',round(g3(r"gaiadr4 .*?'period': '([\d.]+)"),3)==23.248),(r'$11.0\pm0.6$~km',round(g3(r"gaiadr4 .*?'semi_amplitude_primary': '([\d.]+)"),1)==11.0 and round(g3(r"gaiadr4 .*?'semi_amplitude_primary_error': '([\d.]+)"),1)==.6),(r'seen from the edge ($90^\circ$)',round(g3(r"'inclination': '([\d.]+)"))==90),
('148 entries with good transits',len(B)==148),('32 have radii below 0.7',sum(float(r['radius_RJ'])<.7 for r in B)==32),('V1298~Tau~e and K2-309~A~e',{'V1298 Tau e','K2-309 Ae'}<={r['name'] for r in B}),
('the test gave 9.0 per cent, and 4.8 per cent together',g('first_shape_summary',r'SHAPE TEST alone: .*?upper ([\d.]+)')==.09 and g('first_shape_summary',r'TOGETHER.*?upper ([\d.]+)')==.048),
('in only 85 per cent of the trials and that of the shapes alone in 70',g('first_shape_summary',r'f=0\.5 .*?together: ([\d.]+)')==.85 and g('first_shape_summary',r'f=0\.5 .*?above truth ([\d.]+)')==.695),
('a typical limit of 18.5 per cent',g('third_shape',r'quiet stretches: median ([\d.]+)')==.185),('0.15 to 0.9 per cent of the cases',g('third_shape',r'as low as the real one ([\d.]+)')==.0015 and round(g('third_shape',r'FAIR true share 0\.00:.*?as low as the real one ([\d.]+)'),3)==.009),
('in 7 of 20 cases when the density',g('third_plant',r'SUMMARY density off by \+0\.35.*?below 0: (\d+)')==7),('12 of 144 planted rings',g('first_shape_summary',r'planted rings ln B>5: (\d+) of 144')==12),
('fewer than about 22 per cent',(lambda x,y: abs(20+5*__import__('math').log(x/.05)/__import__('math').log(x/y)-22)<1)(g('third_shape',r'FAIR true share 0\.20:.*?no candidate ([\d.]+)'),g('third_shape',r'FAIR true share 0\.25:.*?no candidate ([\d.]+)'))),
('needs about 140 planets',round(60*(3/.03)/eff('2.0'),-1)==140),('with eight more we checked 26',len(K)==26 and all(abs(float(r['radius_paper'])/float(r['radius_catalogue'])-1)<=.005 for r in K if r['name'] not in('Kepler-289 c','Kepler-86 b'))),
(r'the catalogue has %.3f~\RJ\ and %.2f~\MJ, but the paper gives %.3f~\RJ\ and %.2f~\MJ'%tuple(float(kv('Kepler-289 c')[x]) for x in('radius_catalogue','mass_catalogue','radius_paper','mass_paper')),1),(r'has %.3f instead of %.3f~\RJ\ and a mass of %.2f'%tuple(float(kv('Kepler-86 b')[x]) for x in('radius_paper','radius_catalogue','mass_paper')),1),
('With the values of the papers the limit is %s per cent'%pc(g('third_where',r'values of the papers.*?95% ([\d.]+)')),1),('the second most oversized planet of the sample, 1.5 sigma',sorted(cool,key=lambda p:-float(p['offset_sigma']))[1]['name']=='TOI-4465 b'),('fits up',1)]
C=C[:-1]; bad=0
for t,ok in C:
    s=re.sub(r'\s+',' ',t); inn=s in T
    if not(inn and ok): bad+=1; print('PROBLEM' if inn else 'NOT IN TEXT',':',s[:150])
print('%d numbers or groups of numbers checked, %d problems'%(len(C),bad)); sys.exit(bad>0)
