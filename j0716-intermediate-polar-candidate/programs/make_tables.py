"""Writes the two tables of the paper (tex/tab1.tex, tex/tab2.tex) from results/ and tables/. usage: python make_tables.py"""
import json,csv,os,numpy as np; from astropy.time import Time
H=os.path.dirname(os.path.abspath(__file__)); P=lambda *a: os.path.join(H,'..',*a); B,A=[json.load(open(P('results',n+'.json'))) for n in ('b_clock','a_clock')]; M=['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec']; o=[]
g=lambda x: ('$-$%.0f'%abs(x) if x<=-.5 else '%.0f'%abs(x))
for i,s in enumerate(('7','33','34','61','87','88','109','110')):
    t=np.loadtxt(P('data','curve_b_s%03d.csv'%int(s)),delimiter=',',skiprows=1,usecols=0); d=Time(2457000+t.mean(),format='jd').ymdhms; a,b=A[s],B['sector'][s]; q=B['alias']['true']
    o.append('%s & %d %s %d & %s & %.4f(%.0f) & %.4f(%.0f) & %.1f & %.1f & %s $\\pm$ %.0f & %s $\\pm$ %.0f\\\\'%(s,d['day'],M[int(d['month'])-1],d['year'],{'7':'30 min','33':'10 min','34':'10 min'}.get(s,'200 s'),a['f'],a['e_f']*1e4,q['f'][i],q['e'][i]*1e4,a['amp'],b['amp'],g(a['omc_s']),a['e_omc_s'],g(b['omc_s']),b['e_tmax_s']))
open(P('tex','tab1.tex'),'w').write('\n'.join(o)); R=list(csv.DictReader(open(P('tables','nights_2027.csv')))); o=[]
for d in ('2027-01-01','2027-01-15','2027-02-01','2027-02-15','2027-03-01','2027-03-15','2027-03-30'):
    c=['%d %s'%(int(d[8:]),M[int(d[5:7])-1])]
    for n in ('Chile','South_Africa','Australia'): r=[x for x in R if x['evening_date']==d and x['country']==n][0]; c+=['%s--%s'%(r['from_utc'][11:],r['to_utc'][11:]),r['first_maximum_utc'][11:]]
    o.append(' & '.join(c)+'\\\\')
open(P('tex','tab2.tex'),'w').write('\n'.join(o)); print(open(P('tex','tab1.tex')).read()); print(open(P('tex','tab2.tex')).read()); print('RESULT make_tables')
