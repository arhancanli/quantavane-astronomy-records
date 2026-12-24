"""T CrB forecasts: the list of printed forecasts, one line each, with its place in print."""
import csv,json,os
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/data/'; D=json.load(open(H+'eruptions.json')); T={k:[e['t'] for e in v['eruptions']] for k,v in D.items()}
R=[]
def f(star,who,issue,sort,c=None,e=None,lo=None,hi=None,tier='P',reason='',src='',act='auto',cl=None):
    past=[t for t in T.get(star,[]) if t<issue]; nxt=[t for t in T.get(star,[]) if t>=issue]
    a=(nxt[0] if nxt else None) if act=='auto' else act
    R.append(dict(id=len(R)+1,star=star,cluster=cl or star+'-'+(str(int(a)) if a else 'next'),who=who,issue=issue,last=past[-1] if past else '',sort=sort,centre=c,err=e,lo=lo,hi=hi,actual=a,tier=tier,reason=reason,src=src))
t='T CrB'
f(t,'Knight and Lindley 1946',1946.3,'W',lo=2026.0,hi=2028.0,reason='interval 1866 to 1946',src='letters quoted by Shears 2024, RNAAS 8 157, abstract')
f(t,'Schaefer 2010',2009.95,'C',2026.0,reason='mean interval 80 yr',src='0912.4426 Table 21')
f(t,'Schaefer 2019',2019.45,'E',2023.6,1.0,reason='high state like 1938',src='AAS 234; quoted in 2303.04933 and 2009.11902')
f(t,'Luna 2020 (interval)',2020.73,'E',2026.0,3.0,reason='interval of the last two',src='2009.11902 abstract')
f(t,'Luna 2020 (high state)',2020.73,'W',lo=2023.73,hi=2026.73,reason='accretion in the high state',src='2009.11902: within 3-6 years')
f(t,'Schaefer 2023a',2023.18,'E',2025.5,1.3,reason='light curve like 1936 to 1946',src='2303.04933 title')
f(t,'Schaefer and others 2023b',2023.50,'E',2024.4,0.3,reason='dip like 1945',src='ATel 16107')
f(t,'Maslennikova 2023',2023.63,'C',2024.04,reason='light curve like 1946',src='2308.10011 abstract: January 2024')
f(t,'Toala 2024',2024.37,'C',2024.9,reason='light curves shifted by 78.8 yr',src='2405.08980 section 2: 2024.9')
f(t,'Schneider 2024',2024.83,'L',2025.236,0.022,reason='whole number of orbits',src='RNAAS 8 272: 27 Mar 2025, 10 Nov 2025 or later; list with 25 Jun 2026, 8 Feb 2027 in 2607.05200 Table 2 (+-8 d)')
f(t,'Starrfield 2025',2025.12,'W',lo=2025.0,hi=2027.0,reason='several studies',src='2502.10925 abstract: in 2025 or 2026')
f(t,'Luna 2026',2026.06,'E',2026.0,10.0,reason='interval, scatter as U Sco',src='2601.16190 section 4.4: about 10 years')
f(t,'Sello 2026',2026.51,'E',2027.1545,0.09,reason='weights fitted to two intervals',src='2607.05200 Table 4')
f(t,'Pei 2026 (intervals)',2026.53,'E',round(1946.107+79.86,3),1.53,reason='three intervals, 1217 and 1787 taken as real',src='2607.15245 section 3.1')
f(t,'Aydi 2026',2026.68,'E',2026.1,12.0,reason='interval, scatter of other novae',src='2609.06201 section on recurrence')
f(t,'Binder and Graun 2026',2026.82,'W',lo=2027.15,hi=2027.41,reason='empirical timing',src='RNAAS 10 306 abstract: late Feb to late May 2027, most likely 5 March')
f(t,'Kamaya and Endo 2026',2026.89,'W',lo=2027.0,hi=2027.67,tier='Z',reason='stretched 1946 template',src='zenodo 24432611')
f(t,'Liu 2026',2026.50,'W',lo=2029.92,hi=2031.12,tier='Z',reason='own theory',src='zenodo 21058686')
u='U Sco'
f(u,'Schaefer 2005',2004.95,'E',2009.3,1.0,reason='accreted mass from blue light',src='ApJ 621 L53, quoted in 0912.4426 and 1004.2842')
f(u,'Schaefer 2010b',2010.29,'E',2020.0,2.0,reason='accreted mass, mean interval',src='1004.2842 abstract')
f(u,'Schaefer 2019',2019.45,'E',2020.0,0.7,reason='accreted mass',src='AAS 234 title, quoted in 2607.05200')
p='T Pyx'
f(p,'Schaefer 2005',2004.95,'E',2052.0,3.0,reason='accreted mass from blue light',src='ApJ 621 L53, quoted in 0912.4426 and 1109.0065')
f(p,'Selvelli 2008',2008.9,'C',2025.0,reason='accreted mass from ultraviolet',src='quoted in 0912.4426 section 9')
f(p,'Schaefer 2010',2009.95,'W',lo=3009.0,hi=1e6,reason='fading, end of recurrence',src='0912.4426 Table 21: 10^3 to 10^6 years from now')
o='RS Oph'
f(o,'van Loon 2009',2009.0,'C',2015.0,reason='pattern of intervals 9, 22, 22',src='quoted in 0912.4426 section 9')
f(o,'Schaefer 2010',2009.95,'C',2021.0,reason='mean interval 14.7 yr',src='0912.4426 Table 21')
f(o,'Schaefer 2019',2019.45,'E',2021.0,6.0,reason='mean interval',src='AAS 234 title, quoted in 2607.05200')
for s,c,a,l in (('IM Nor',2084.0,None,2002.045),('CI Aql',2024.0,None,2000.35),('V2487 Oph',2016.0,None,1998.46),('V394 CrA',2017.0,None,1987.57)): 
    f(s,'Schaefer 2010',2009.95,'C',c,reason='mean interval, missed eruptions allowed for',src='0912.4426 Table 21',act=a); R[-1]['last']=l
f('V745 Sco','Schaefer 2010',2009.95,'C',2010.0,reason='mean interval 21 yr',src='0912.4426 Table 21')
f('V3890 Sgr','Schaefer 2010',2009.95,'C',2015.0,reason='mean interval 25 yr',src='0912.4426 Table 21')
m='M31N2008-12a'
f(m,'Henze 2015a',2015.31,'W',lo=2015.75,hi=2016.0,reason='one-year interval',src='1504.06237 abstract: Oct-Dec 2015')
f(m,'Henze 2015b',2015.645,'E',2015.737,0.055,reason='175 +- 11 d, two eruptions a year',src='1508.06205 section 3: late Sep, 1 sigma early Sep to mid Oct')
f(m,'Darnley 2016',2016.57,'E',2016.71,0.083,reason='fit with 174 +- 10 d',src='1607.08082: mid Sep 2016, 1 sigma about 1 month')
n='M31N2017-01e'
f(n,'Shafter 2022',2022.87,'E',2024.749,0.0575,reason='mean interval 929.5 d',src='2211.06834: 01 October 2024 +- 3 weeks')
f(n,'Shafter 2024',2024.77,'E',2027.2,0.085,reason='mean interval 924.0 d',src='2410.07105: 2027 March, give or take about a month')
w=csv.DictWriter(open(H+'forecasts.csv','w',newline=''),fieldnames=list(R[0])); w.writeheader(); w.writerows([{k:('' if v is None else v) for k,v in r.items()} for r in R])
json.dump(dict(four=[.6177,.6293,.4462,.4384],periods=[dict(P=227.5786,src='+0.0099, Fekel error'),dict(P=227.5588,src='-0.0099'),dict(P=227.4586,src='before 1946, Schaefer 2025'),dict(P=227.504,src='mean 1866 to 1946 with his drift')],rsoph=dict(P=453.6,e=.4,jd2021=2459435.0)),open(H+'orbit.json','w'))
print(len(R),'forecasts;',{s:sum(r['sort']==s for r in R) for s in 'EWCL'},'clusters',len({r['cluster'] for r in R}))
