"""Writes the four small tables of the paper from tables/*.csv and the logs.   python programs/make_tables_tex.py"""
import csv,os
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); rd=lambda p: list(csv.DictReader(open(p,encoding='utf-8')))
F={int(r['number']):r for r in rd('tables/finished.csv')}; e=lambda n:'%.1f'%abs(float(F[n]['printed_errors'])); side=lambda n:'after' if float(F[n]['printed_errors'])>0 else 'before'
def row(n,star,date,cite,came): inside=abs(float(F[n]['printed_errors']))<=1; return r'%s & %s & \cite{%s} & %s & %s %s & %s\\'%(star,date,cite,came,e(n),side(n),'yes' if inside else 'no')
R=[row(19,'U Sco',r'$2009.3\pm1.0$','S05,S10','28 January 2010'),row(20,'U Sco',r'$2020\pm2$','S10b','6 June 2022'),row(21,'',r'$2020.0\pm0.7$','S19',''),row(22,'T Pyx',r'$2052\pm3$','S05,S10','14 April 2011'),row(27,'RS Oph',r'$2021\pm6$','S19','8 August 2021'),
row(35,'M31N 2008-12a','early Sept. to mid-Oct. 2015','He15b','28 August 2015'),row(36,'M31N 2008-12a','21 Aug. to 13 Oct. 2016','D16','12 December 2016'),
r'\quad same fit, 2017 to 2020 & four more dates, $\pm27$ days & \cite{D16} & 31 Dec., 6 Nov., 6 Nov., 30 Oct. & %s, %s, %s, %s after & no\\'%tuple(e(n) for n in (40,42,44,46)),row(37,'M31N 2017-01e',r'1 Oct. 2024 $\pm$ 3 weeks','Sh22','6 August 2024')]
open('tex/tab_finished.tex','w').write('\n'.join(R)+'\n')
C=rd('tables/countings.csv'); L=['As frozen: first list, finished and unfinished forecasts','Finished only, corrected list; five dates of one fit as one case','\\quad the same, each of the five dates as its own case','\\quad U Sco with the eruption of 2016.78, five dates as one case','\\quad U Sco with the eruption of 2016.78, five dates apart']; V=['undecided']+['added later']*4
C=[C[0],C[1],C[2],C[3],C[4]]; f=lambda s:'%.1f'%float(s) if float(s)>=10 else '%.2f'%float(s)
open('tex/tab_count.tex','w').write('\n'.join(r'%s & %s & %s & %s (%s to %s) & %s\\'%(l,c['eruptions'],'%.1f'%float(c['inside_one_error']) if c is C[0] else '%.0f'%float(c['inside_one_error']),f(c['K']),f(c['K_low']),f(c['K_high']),v)+(r'\midrule' if c is C[0] else '') for l,c,v in zip(L,C,V))+'\n')
A=rd('tables/variations.csv'); laws={'ln interval normal','Brownian passage','Weibull'}
def rng(rec,tn,k): v=[100*float(r[k]) for r in A if r['record']==rec and r['learnt_from'] in tn]; assert len(v)==3*len(tn); return '%.0f to %.0f'%(min(v),max(v))
ALL=('all seven novae','all seven, U Sco with 2016.78'); GAL=('four novae of our Galaxy',)
open('tex/tab_chance.tex','w').write('\n'.join(r'%s & %s & %s & %s & %s\\'%(l,rng(r,ALL,'by_end_2027'),rng(r,GAL,'by_end_2027'),rng(r,ALL,'by_end_2031'),rng(r,GAL,'by_end_2031')) for l,r in (('1866 and 1946 only','A'),('1787 as well','B'),('1217 and 1787 as well','C'),('weighted mean ($\\frac12$, $\\frac14$, $\\frac14$)','mix')))+'\n')
W=rd('tables/windows_2027.csv')
def w(n,k): v=[100*float(r[k]) for r in W if r['window']==n]; assert len(v)==9; return '%.1f to %.1f'%(min(v),max(v))
Q=[('24 January to 30 March (26 February $\\pm$ 33 days)','Se26','intervals, fitted','24 January to 30 March 2027'),('31 January to 16 February (8 February $\\pm$ 8 days)','Sn24,Se26','whole number of orbits','31 January to 16 February 2027'),('late February to late May','Bi26','interval pattern','late February to late May 2027'),('any of these three','','','any of these three'),('January to August (deposit)','Ka26','stretched 1946 curve','January to August 2027'),('until the end of 2027 (``2026 or 2027\'\')','Sh24','one interval','until the end of 2027')]
open('tex/tab_windows.tex','w').write('\n'.join(r'%s & %s & %s & %s & %s\\'%(a,'\\cite{%s}'%c if c else '',m,w(n,'chance_mixture'),w(n,'chance_1866_1946_only')) for a,c,m,n in Q)+'\n'); print('RESULT tables',[sum(1 for _ in open('tex/tab_%s.tex'%k)) for k in ('finished','count','chance','windows')])
