"""Forecasts against the record of past intervals, in bits (score 2 of the rule).   python programs/bits.py   (numpy, scipy)
First list as frozen: first_run/logs/run2_scores.log and check/logs/bits.log. Here: the corrected list."""
import csv,os,math
from scipy.stats import norm
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from models import *
os.chdir(P); num=lambda s: float(s) if s else None; X=[x for x in csv.DictReader(open('tables/forecasts.csv',encoding='utf-8'))]
use=[x for x in X if (x['form']=='error' and x['came']) or int(x['number']) in (1,3,4,5,6,7,13,16,38)]; use=[x for x in use if not(x['star']=='M31N 2008-12a' and int(x['number'])>38)]
LAST={'T CrB':T0,'U Sco 2010':1999.153,'U Sco 2022':2010.077,'T Pyx 2011':1967.04,'RS Oph 2021':2006.118,'M31N 2008-12a 2015':2014.753,'M31N 2008-12a 2016':2015.656,'M31N 2017-01e 2024':2022.174,'M31N 2017-01e next':2024.598}; NM=lambda s:s.replace('M31N 20','M31N20') if s!='T CrB' else s
memo={}
def run(l,eps,u):
    cl={}
    for x in use:
        s=NM(x['star']); t0=float(x['issued']); last=LAST.get(x['case'],T0); k=(l,s,t0)
        if k not in memo: memo[k]=Law(l,[I1] if s=='T CrB' else intervals(s,t0,l),[intervals(o,t0,l) for o in ALL if o!=s])
        M=memo[k]; case=x['case']; came=num(x['came'])
        if u and x['number']=='20': case,came='U Sco 2016',2016.78
        t=came or NOW; b=(M.f(t-last) if came else M.S(t-last))/M.S(t0-last)
        if x['form']=='error': c,e=num(x['centre']),num(x['error']); up=norm.sf((t0-c)/e); p=(norm.pdf((t-c)/e)/e if came else norm.sf((t-c)/e))/up
        else: a,h=max(num(x['from']),t0),num(x['to']); p=(float(a<=t<=h)/(h-a) if came else min(1,max(0,(h-t)/(h-a))))
        cl.setdefault(case,[]).append(math.log2(((1-eps)*p+eps*b)/b))
    return cl
tot=lambda c:sum(sum(v)/len(v) for v in c.values())
for l,n in enumerate(LAWS):
    for u in (0,1): c=run(l,.05,u); print('%-20s U Sco %s: sum %.2f over %d cases, finished ones %.2f | floor 1 per cent %.1f, 20 per cent %.1f'%(n,'with 2016.78' if u else 'one interval',tot(c),len(c),tot({k:v for k,v in c.items() if not k.endswith('next')}),tot(run(l,.01,u)),tot(run(l,.2,u))))
print('RESULT bits',len(use),'forecasts')
