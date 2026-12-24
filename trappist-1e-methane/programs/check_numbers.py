"""Compares the numbers printed in the paper with the tables. Needs only Python 3 itself.   python programs/check_numbers.py"""
import os,re,csv,math,hashlib
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); rd=lambda p:open(p,encoding='utf-8').read(); T=re.sub(r'\s+',' ',rd('tex/paper.tex')); TB=rd('tex/tab_main.tex')+rd('tex/tab_air.tex'); C=lambda p:list(csv.DictReader(open('tables/'+p+'.csv',encoding='utf-8'))); bad=n=0
def ck(text,*pairs):
    "text must stand in the paper (or in one of its tables); each pair: number as printed, value from the tables"
    global bad,n
    if text not in T and text not in TB: bad+=1; print('NOT IN THE TEXT:',text)
    for s,v in pairs:
        n+=1; k=len(s.split('.')[1]) if '.' in s else 0
        if abs(float(v)-float(s))>.5001*10**-k or s.lstrip('+-') not in text: bad+=1; print('DIFFERS: "%s" in "%s", tables say %.5g'%(s,text[:80],float(v)))
def yes(what,x):
    global bad,n
    n+=1
    if not x: bad+=1; print('FALSE:',what)
A='6% CH4, clear, 1.5 bar'; O='1% CO2, clear, 1 bar'; M={(r['air'],r['fit'],r['group']):r for r in C('means')}; V=C('versions'); W={(r['air'],r['group']):r for r in V}; S=C('strength_per_visit'); N={r['air']:r for r in C('named_airs')}; P={(float(r['share_of_CH4']),float(r['pressure_bar'])):r for r in C('map_methane')}; R={(r['spectrum'],r['air']):r for r in C('other_reduction')}
F3,P3,P1,P2,DP='fit 3 (main)','fit 3, plain mean','fit 1, plain mean','fit 2, plain mean','table of deposit 25069868, plain mean'
def m(a,f,g): r=M[a,f,g]; return float(r['strength']),float(r['error']),float(r['excluded_sigma']),float(r['seen_sigma'])
o,w,al=m(A,F3,'4 visits of 2023'),m(A,F3,'15 visits since'),m(A,F3,'all 19')
# ---------- 1. the main fit again from the single visits: random effects with a Hartung-Knapp error, own code (errors of the visits taken as independent)
def combine(x,e):
    k=len(x); best=None
    for i in range(0,401):
        t=i*.005; q=[1/(s*s+t*t) for s in e]; mu=sum(a*b for a,b in zip(x,q))/sum(q); l=.5*(-sum(math.log(b) for b in q)+sum(b*(a-mu)**2 for a,b in zip(x,q))+math.log(sum(q)))
        if best is None or l<best[0]: best=(l,mu,(max(1,sum(b*(a-mu)**2 for a,b in zip(x,q))/(k-1))/sum(q))**.5)
    return best[1:]
E=[(r['visit'].startswith('1331'),float(r['fit3']),float(r['fit3_error'])) for r in S if r['air']==A and r['planet']=='e']; yes('19 transits of e',len(E)==19); yes('15 of b',sum(r['air']==A and r['planet']=='b' for r in S)==15)
for q,ref,nm in (([x for x in E if x[0]],o,'old'),([x for x in E if not x[0]],w,'new'),(E,al,'all')):
    a=combine([x[1] for x in q],[x[2] for x in q]); print('%-4s from the single visits %+.3f +- %.3f, in means.csv %+.3f +- %.3f'%(nm,*a,*ref[:2])); yes('main result again, '+nm,abs(a[0]-ref[0])<.03 and abs(a[1]-ref[1])<.02)
# ---------- 2. abstract and result
ck('The four transits of 2023 give $0.44\\pm0.16$, the fifteen since then $-0.14\\pm0.14$.',('0.44',o[0]),('0.16',o[1]),('-0.14',w[0]),('0.14',w[1])); ck('All 19 together give $-0.01\\pm0.13$ and exclude this air at about 5 sigma, and at 3.7 in the weakest of eight versions.',('-0.01',al[0]),('0.13',al[1]),('5',al[2]),('3.7',W['6% CH4, 1.5 bar','e all']['weakest']))
ck('at $A=0.44\\pm0.16$, and the fifteen since do not, at $A=-0.14\\pm0.14$.',('0.44',o[0])); vn=[float(W['6% CH4, 1.5 bar','e new'][k]) for k in ('main','v1','v2','v3','v4','v5','v6','v7')]; va=[float(W['6% CH4, 1.5 bar','e all'][k]) for k in ('main','v1','v2','v3','v4','v5','v6','v7')]
ck('The new visits alone exclude the 6 per cent air at 4.9 sigma.',('4.9',w[2])); ck('for the new visits they give 3.9 to 4.9 sigma, for all 19 visits 3.7 to 5.2.',('3.9',min(vn)),('4.9',max(vn)),('3.7',min(va)),('5.2',max(va))); ck('taken visit by visit, it is 4.9.',('4.9',m(A,F3,'15 pairs e minus b')[2]))
ck('$0.44$ is 2.7 times its error',('2.7',o[0]/o[1])); z=[m(A,f,'4 visits of 2023')[3] for f in (F3,P3,P1,P2)]; ck('it differs from zero at 1.4 to 1.8 sigma',('1.4',min(z)),('1.8',max(z)))
df=lambda a,b:(a[0]-b[0])/math.hypot(a[1],b[1]); nf='15 since, without 6456-001'; ck('differ by 2.7 times the combined error in the main version, and by 2.3, 2.5 and 3.1 times in fits 3, 1 and 2 without the flare visit.',('2.7',df(o,w)),*[(s,df(m(A,f,'4 visits of 2023'),m(A,f,nf))) for s,f in (('2.3',P3),('2.5',P1),('3.1',P2))])
def corr(a,b,flare):
    q=[(float(r[a]),float(r[b])) for r in S if r['air']==A and r['planet']=='e' and r[a] and r[b] and (flare or r['visit']!='6456-001')]; k=len(q); x=sum(i for i,_ in q)/k; y=sum(j for _,j in q)/k; return sum((i-x)*(j-y) for i,j in q)/math.sqrt(sum((i-x)**2 for i,_ in q)*sum((j-y)**2 for _,j in q))
ck('correlated by only 0.28',('0.28',corr('fit1','fit2',True))); ck('the correlation is 0.77 between fits 1 and 2, and 0.79 and 0.94 between fit~3 and these two.',('0.77',corr('fit1','fit2',False)),('0.79',corr('fit1','fit3',False)),('0.94',corr('fit2','fit3',False)))
f=next(r for r in S if r['visit']=='6456-001' and r['air']==A and r['planet']=='e'); ck('the fits give $+1.5$, $-1.8$ and $-0.8\\pm0.7$.',('1.5',f['fit1']),('-1.8',f['fit2']),('-0.8',f['fit3']),('0.7',f['fit3_error'])); yes('date of the flare visit',f['date']=='2024-07-05')
u=R['e_uncorrected',A]; c=R['e_bcorr_diff',A]; ck('gives $-0.12\\pm0.10$, and $-0.19\\pm0.14$ for their version corrected with b',('-0.12',u['strength']),('0.10',u['error']),('-0.19',c['strength']),('0.14',c['error']))
d=[m(A,DP,g) for g in ('all 19','all, without 6456-001','4 visits of 2023',nf)]; ck('our weights give $+0.54\\pm0.25$ for all 19 visits, which excludes $A=1$ at only 1.7 sigma, and $+0.37\\pm0.19$ (2.9 sigma) without the flare visit.',('0.54',d[0][0]),('0.25',d[0][1]),('1.7',d[0][2]),('0.37',d[1][0]),('0.19',d[1][1]),('2.9',d[1][2])); ck('$+0.93\\pm0.33$ in 2023 and $+0.21\\pm0.21$ since',('0.93',d[2][0]),('0.33',d[2][1]),('0.21',d[3][0]),('0.21',d[3][1]))
b=m(A,F3,'b alone'); ck('gives $+0.06\\pm0.09$.',('0.06',b[0]),('0.09',b[1]))
# ---------- 3. which air
yes('1 per cent from 0.3 bar, 6 per cent from 0.03 bar, 3 sigma in all 18',all(float(r['excluded_sigma_weakest_of_18'])>=3 for (x,p),r in P.items() if (x>=.01 and p>=.3) or (x>=.06 and p>=.03))); yes('and not at the next lower pressure',float(P[.01,.1]['excluded_sigma_weakest_of_18'])<3 and float(P[.06,.01]['excluded_sigma_weakest_of_18'])<3)
k=N['6% CH4 1.5 bar at 200 K']; ck('at 200\\,K the 6 per cent air at 1.5\\,bar is excluded at 4.3 sigma, and at 2.8 in the weakest version',('4.3',k['excluded_all_main']),('2.8',k['excluded_all_weakest']))
g=[r for a,r in N.items() if a.startswith('Glidden') and a.endswith(', refraction')]; yes('three best models',len(g)==3); x=[float(r['excluded_all_main']) for r in g]; y=[float(r['excluded_all_weakest']) for r in g]; ck('are excluded at 3.1 to 3.7 sigma in the main version, but only at 0.8 to 2.0 in the weakest.',('3.1',min(x)),('3.7',max(x)),('0.8',min(y)),('2.0',max(y)))
k=W['6% CH4, 0.01 bar','e new']; ck('the new visits give 4.0 sigma, and 2.99 in the weakest version.',('4.0',k['main']),('2.99',k['weakest']))
# ---------- 4. carbon dioxide
q=[m(O,f,g) for f,g in ((F3,'all 19'),(P1,'all 19'),(P2,'all 19'))]; ck('All 19 visits give $+0.08\\pm0.12$ in fit~3, $-0.01\\pm0.13$ in fit~1 and $+0.40\\pm0.18$ in fit~2.',('0.08',q[0][0]),('0.12',q[0][1]),('-0.01',q[1][0]),('0.13',q[1][1]),('0.40',q[2][0]),('0.18',q[2][1])); ck('Fit~2 excludes this air at only 2.9 sigma, and at 1.8 when b is used',('2.9',q[2][2]),('1.8',m(O,P2,'pairs e minus b')[2])); ck('For 400 parts per million the weakest version of fit~3 gives 2.6.',('2.6',min(float(r['weakest']) for r in V if r['air']=='0.04% CO2, 1 bar' and r['group'] in ('e all - mean b','pairs'))))
q=[m(O,f,'15 visits since') for f in (F3,P1,P2)]; ck('$+0.27\\pm0.12$, $+0.11\\pm0.13$ and $+0.61\\pm0.18$, which is 1.9, 0.9 and 2.9 sigma.',('0.27',q[0][0]),('0.12',q[0][1]),('0.11',q[1][0]),('0.13',q[1][1]),('0.61',q[2][0]),('0.18',q[2][1]),('1.9',q[0][3]),('0.9',q[1][3]),('2.9',q[2][3])); k=m(O,F3,'4 visits of 2023'); ck('($-0.43\\pm0.26$ in fit~3)',('-0.43',k[0]),('0.26',k[1])); u=R['e_uncorrected',O]; k=m(O,DP,'15 visits since'); ck('gives $+0.11\\pm0.15$, and the table of \\citet{Jimenez2026} $-0.28\\pm0.22$ for the new visits.',('0.11',u['strength']),('0.15',u['error']),('-0.28',k[0]),('0.22',k[1]))
# ---------- 5. the two tables line by line, the rules, the logs
sg=lambda x:('$-$' if float(x)<0 else '+')+'%.2f'%abs(float(x))
for line,g3,g in zip(rd('tex/tab_main.tex').strip().split('\n'),('4 visits of 2023','15 visits since',None,'all 19','15 pairs e minus b','b alone'),('4 visits of 2023','15 visits since',nf,'all 19','pairs e minus b','b alone')):
    for f,gg in ((F3 if g3 else P3,g3 or g),(P1,g),(P2,g)): r=M[A,f,gg]; yes('table 1: '+line[:40]+f,f"{sg(r['strength'])} $\\pm$ {float(r['error']):.2f} ({float(r['excluded_sigma']):.1f})" in line)
for lab,key in (('1.5 bar, 250 K','6% CH4 1.5 bar, plain'),('bending of light &','6% CH4 1.5 bar, N2 and refraction'),('300 K &','6% CH4 1.5 bar at 300 K'),('280 to 200 K','6% CH4 1.5 bar, adiabat 280-200 K'),('0.1\\% methane','CH4 0.1% 1 bar, N2 and refraction')):
    line=next(l for l in rd('tex/tab_air.tex').split('\n') if lab in l); r=N[key]; yes('table 2: '+lab,sg(r['strength_all_19']) in line and all('%.1f'%float(r[k]) in line for k in ('excluded_all_main','excluded_all_weakest','excluded_new_main','excluded_new_weakest')))
for p,h in (('rules/RULE.md','380f823b52fb3519'),('rules/RULE3.md','87d6848182fe92ef')): yes('hash of '+p,hashlib.sha256(open(p,'rb').read()).hexdigest().startswith(h) and h in T)
L=rd('logs/fit3_third.log'); yes('injected air comes back at 0.995',"('CH4', 0.06, 1.5) comes back at 0.995" in L and 'comes back at 0.995.' in T); yes('189 invented transits, 0.96','fake transits 189, width of z 0.96' in L and '189 empty places of the same visits scatter 0.96 times' in T)
L=rd('logs/fit1_main.log'); yes('fit 1 as first run','(-0.05, 0.09' in L and '$-0.05\\pm0.09$' in T); yes('best of 191, 1.2 sigma, 0.58','z 1.15 chance with price 0.576' in L and 'best 1.2 sigma, chance 0.58' in T); yes('1.13 in the control of fit 1','1.13' in rd('logs/fit1_ctrl.log'))
L=rd('logs/fit3_expect.log'); yes('expected correlation 0.57','expected 0.57 (95%' in L and 'to expect about 0.57' in T); yes('scatter 0.70 invented, 0.66 real',"noise-only scatter of a visit: {'P1': '0.70" in L and "real scatter of visits: {'P1': '0.66'" in L and 'scatter by 0.70 per visit, and the real ones by 0.66' in T)
q=[(float(a),float(b)) for a,b in re.findall(r"lane extraction ([+-][\d.]+), own extraction ([+-][\d.]+)",rd('logs/fit3_extract2.log'))]; ck('the strengths moved by 0.03 at most',('0.03',max(abs(a-b) for a,b in q)))
q=[float(x) for x in re.search(r'CH4 mine 0.1 / 1 bar (\d+) (\d+) printed (\d+) (\d+)',rd('logs/fit1_check_planet_c.log')).groups()]; ck('17 to 21 per cent weaker',('17',100-100*q[1]/q[3]),('21',100-100*q[0]/q[2]))
low=[float(re.search(r'excluded at\s+([-\d.]+)',l).group(1)) for s in '123' for l in rd(f'logs/fit2_state{s}.log').split('\n') if 'CH4 0.06 1.5 bar' in l and 'b alone' not in l]; yes('six lines of fit 2',len(low)==6); ck('excluded at 3.9 sigma or more by its own errors',('3.9',min(low)))
print('RESULT',n,'comparisons,',bad,'wrong'); raise SystemExit(bad>0)
