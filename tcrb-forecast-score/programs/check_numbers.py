"""Checks the numbers of the paper against the tables and logs. Needs only Python 3 itself.   python programs/check_numbers.py"""
import os,re,csv,hashlib
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); rd=lambda p: open(p,encoding='utf-8').read(); tb=lambda p: list(csv.DictReader(open(p,encoding='utf-8')))
T=re.sub(r'\s+',' ',rd('tex/paper.tex')); n=bad=0
def ck(text,*pairs):
    """text must stand in the paper; each pair is (number as printed, value from the files)"""
    global n,bad
    if text not in T: bad+=1; print('NOT IN THE TEXT:',text)
    for s,v in pairs:
        n+=1; k=len(s.split('.')[1]) if '.' in s else 0
        if not(abs(v-float(s))<=.5*10**-k+1e-9 and re.search(r'(?<![\d.])'+re.escape(s)+r'(?![\d]|\.\d)',text)): bad+=1; print('DIFFERS: "%s" in "%s", files say %.4f'%(s,text[:80],v))
def yes(what,x):
    global n,bad
    n+=1
    if not x: bad+=1; print('FALSE:',what)
g=lambda p,s,k=1: float(re.search(p,s).group(k))
F=tb('tables/forecasts.csv'); N={int(r['number']):r for r in F}; C=tb('tables/countings.csv'); E=tb('tables/finished.csv'); V=tb('tables/variations.csv'); W=tb('tables/windows_2027.csv'); S=tb('tables/silence.csv'); H=tb('tables/chances.csv')
one,check=rd('first_run/logs/run2_scores.log'),rd('check/logs/score.log'); sc=rd('logs/score.log'); bt=rd('logs/bits.log'); cb=rd('check/logs/bits.log'); orb=rd('check/logs/orbit.log'); f1=rd('first_run/logs/run2_orbit.log'); iv=rd('check/logs/intervals.log'); fi=rd('first_run/logs/run1_check.log'); mo=rd('check/logs/more.log')
# the rule
yes('checksum of the rule',hashlib.sha256(open('rule/RULE.md','rb').read()).hexdigest()==rd('rule/RULE.sha256').split()[0])
# the list
t=[r for r in F if r['star']=='T CrB']; new=[r for r in F if r['list']=='added later']
ck('We collected 55 printed statements about the next eruption of 12 recurrent novae, 24 of them about this star',('55',len(F)),('12',len({r['star'] for r in F})),('24',len(t)))
ck('A first run used 38 statements',('38',len(F)-len(new))); ck('we added 17 statements',('17',len(new))); ck('the table of all 55 statements',('55',len(F))); yes('first list as in the first run',len(tb('first_run/data/forecasts.csv'))==38)
NOW=2026.98; past=lambda r: (float(r['to'])<NOW if r['to'] else float(r['centre'])+float(r['error'] or 0)<NOW)
yes('dates before 2026 from the light curve have gone by, but for the year 2026',[int(r['number']) for r in t if r['method'].startswith('light curve') and float(r['issued'])<2026 and not past(r)]==[50] and float(N[50]['to'])==2027.0)
yes('interval forecasts mostly open',sorted(int(r['number']) for r in t if r['method']=='intervals' and 'no forecast' not in r['form'] and past(r))==[2]); ck('the third by 8.6 of its printed errors',('8.6',(NOW-float(N[7]['centre']))/float(N[7]['error'])))
ck('$2025.5\\pm1.3$ stands for ``from 2024.2 to 2026.8\'\'',('2024.2',float(N[6]['from'])),('2026.8',float(N[6]['to']))); ck('26 February 2027 $\\pm$ 33 days',('33',float(N[13]['error'])*365.25)); w3=[float(r['error']) for r in F if 'no forecast' in r['form']]; yes('three widths',len(w3)==3); ck('Three widths of 1.5 to 12 years',('1.5',min(w3)),('12',max(w3)))
# finished eruptions
ck('two or fewer of seven would come up in 4 per cent of cases',('4',100*g(r'2 inside one error: chance ([\d.]+)',check))); c=lambda i,k: float(C[i][k]); yes('seven eruptions, two inside, five stars',c(1,'eruptions')==7 and c(1,'inside_one_error')==2 and len({r['star'] for r in E})==5)
ck('It gave $K=2.63$ with a range of 0.78 to 13.6',('2.63',g(r'K ([\d.]+) +95% ([\d.]+) to ([\d.]+)',one)),('0.78',g(r'K ([\d.]+) +95% ([\d.]+) to ([\d.]+)',one,2)),('13.6',g(r'K ([\d.]+) +95% ([\d.]+) to ([\d.]+)',one,3)))
ck('1.6 of its 3.6 eruptions inside are not decided yet',('1.6',9*g(r'not yet decided ([\d.]+)',sc)),('3.6',c(0,'inside_one_error'))); yes('frozen counts agree in three programs',abs(c(0,'K')-2.63)<.006 and 'K 2.63 95% 0.78 to 13.57' in rd('first_run/logs/prog2_scores.log') and re.search(r'first list.*K 2.63 \(0.78-13.57\)',check))
ck('$2016.78\\pm0.10$ was missed',); ck('which came 1.6 errors early',('1.6',(2020-2016.78)/2)); yes('all four later counts above 1',all(c(i,'K_low')>1 for i in (1,2,3,4))); p=[float(x) for x in re.findall(r'resampled K up to 1: ([\d.]+)',sc)]; ck('comes up in 2.3 per cent of cases',('2.3',100*p[1])); yes('others clearly below 2.5 per cent',max(p[2:])<.005)
k=[float(x) for x in re.findall(r'clean list without one group of authors \(\d\) +n +\d+ cases \d+ \| K ([\d.]+)',check)]; yes('four groups',len(k)==4); ck('stays between 2.6 and 3.4',('2.6',min(k)),('3.4',max(k)))
r=re.search(r'sum over 9 clusters (-[\d.]+) \(95% (-[\d.]+) to (-[\d.]+)\)',one); ck('by 12.5 bits in all (3.3 to 22.0), a factor of 2.6 per case',('12.5',-float(r[1])),('3.3',-float(r[3])),('22.0',-float(r[2])),('2.6',2**(-float(r[1])/9)))
b2=[-float(x) for x in re.findall(r'^(?:ig|wb) eps .05 sum (-[\d.]+)',cb,re.M)]; ck('Two other stand-ins give 12.1 and 11.4 bits',('12.1',b2[0]),('11.4',b2[1])); u=lambda s: [-float(x) for x in re.findall(s+r': sum (-[\d.]+)',bt)]; a,b=u('one interval'),u('with 2016.78'); ck('the corrected list 11.5 to 12.4, and 13.4 to 14.7',('11.5',min(a)),('12.4',max(a)),('13.4',min(b)),('14.7',max(b)))
fl=[-float(x) for x in re.findall(r'floor 1 per cent (-[\d.]+)',bt)][0::2]+[g(r'eps .01 -([\d.]+)',cb)]; ft=[-float(x) for x in re.findall(r'20 per cent (-[\d.]+)',bt)][0::2]+[g(r'\.20 -([\d.]+)',cb)]; ck('with 1 per cent it is 17 bits, with 20 per cent 7',('17',sum(fl)/4),('7',sum(ft)/4))
# orbit
h=re.search(r'Hinkle.*cycles ([\d.]+).*chance ([\d.]+), after 8 looks ([\d.]+)',orb); ck('127.99 orbits between 1866 and 1946',('127.99',float(h[1]))); ck('in 1.2 per cent of cases, or 9 per cent',('1.2',100*float(h[2])),('9',100*float(h[3]))); o=re.search(r'chance ([\d.]+), after 8 trials ([\d.]+)',f1); ck('found 3 and 24 per cent',('3',100*float(o[1])),('24',100*float(o[2]))); ck('no preferred phase (chance 0.74)',('0.74',g(r'all nine P=453.6 R=[\d.]+ Rayleigh p=([\d.]+)',f1)))
# chances
ALL=('all seven novae','all seven, U Sco with 2016.78'); GAL=('four novae of our Galaxy',); BAND=ALL+GAL; f=lambda rec,tn,k: [100*float(r[k]) for r in V if r['record'] in rec and (tn is None or r['learnt_from'] in tn)]; a7,a1='by_end_2027','by_end_2031'; mix,rec=('mix',),('A','B','C','mix')
m7,m1=f(mix,ALL,a7),f(mix,ALL,a1); r7,r1=f(rec,BAND,a7),f(rec,BAND,a1); yes('nine models',len(f(mix,BAND,a7))==9)
for s in ('is 9 to 14 per cent by the end of 2027 and 38 to 47 per cent by the end of 2031','9 to 14 per cent by the end of 2027 and 38 to 47 by the end of 2031'): ck(s,('9',min(m7)),('14',max(m7)),('38',min(m1)),('47',max(m1)))
for s in ('stretch this to 3 to 23 and 13 to 74','with 3 to 23 and 13 to 74 over all records'): ck(s,('3',min(r7)),('23',max(r7)),('13',min(r1)),('74',max(r1)))
ck('the full range to 2 to 25 and 12 to 76',('2',min(f(rec,None,a7))),('25',max(f(rec,None,a7))),('12',min(f(rec,None,a1))),('76',max(f(rec,None,a1)))); z=re.search(r'2031.50-2032.00.*?sum +([\d.]+)',rd('first_run/logs/run1_table.log')); y=re.search(r'2027.50-2028.00.*?sum +([\d.]+)',rd('first_run/logs/run1_table.log')); ck('gave 9 and 39 per cent in the first run',('9',100*float(y[1])),('39',100*float(z[1])))
m=[100*float(x) for x in re.findall(r'(?:ig|wb) all n 40 .*?middle 68: ([\d.]+)',iv)]+[100*g(r'n 40 .*?middle 68: ([\d.]+)',fi)]; yes('three laws tested',len(m)==3); ck('they put 68 to 72 per cent of 40 past intervals',('68',min(m)),('72',max(m)))
q=[100*float(r['A']) for r in S]; ck('had a chance of 44 to 49 per cent',('44',min(q)),('49',max(q))); x=re.search(r'longer than 1.0142 times the last one: (\d+) of (\d+)',mo); ck('18 of 38 intervals were longer than 1.014 times',('18',float(x[1])),('38',float(x[2])),('1.014',(NOW-1946.107)/79.74))
# windows
v=lambda w,k='chance_mixture',tn=BAND: [100*float(r[k]) for r in W if r['window']==w and r['learnt_from'] in tn]; L=v('any of these three'); ck('with a chance of 2 to 5 per cent',('2',min(L)),('5',max(L))); ck('Luck does this in 2 to 5 per cent of cases (3 to 5 if the spread',('3',min(v('any of these three',tn=ALL))),('5',max(L)))
ck('by a factor of 65 at most, and of 19',('65',100/min(L)),('19',100/max(L))); e=[100-100*float(r['chance']) for r in H if r['record']=='mix' and r['date']=='2027.41']; yes('nine models for May',len(e)==9); ck('silence until the end of May has a chance of 94 to 98 per cent',('94',min(e)),('98',max(e)))
# the four tables of the paper are written from the files again and compared
import subprocess,sys
names=['tex/tab_%s.tex'%x for x in ('finished','count','chance','windows')]; old=[rd(p) for p in names]; subprocess.run([sys.executable,'programs/make_tables_tex.py'],check=True,stdout=subprocess.DEVNULL); yes('tables of the paper follow from the files',old==[rd(p) for p in names])
cited={x for s in re.findall(r'\\cite[pt]?(?:\[[^\]]*\])*\{([^}]*)\}',T+''.join(old)) for x in s.split(',')}; listed=set(re.findall(r'\\bibitem\{([^}]*)\}',T)); yes('every reference cited and listed',cited==listed)
print('%d checks, %d problems'%(n,bad)); sys.exit(bad>0)
