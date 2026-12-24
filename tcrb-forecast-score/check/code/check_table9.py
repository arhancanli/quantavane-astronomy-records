"""independent check: Table 9 of Darnley+ 2016 (nine printed dates with 1 sigma ranges) against the eruptions that came; effect on the record"""
import importlib.util,sys,datetime as dt,numpy as np
sys.argv=['x','none']; sp=importlib.util.spec_from_file_location('tr',__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'check_main.py')); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
T9=[('2016-b',(2016,9,16),(2016,8,21),(2016,10,13),(2016,12,12.32)),('2017-b',(2017,9,7),(2017,8,11),(2017,10,4),(2017,12,31.58)),('2018-b',(2018,8,26),(2018,7,30),(2018,9,22),(2018,11,6.67)),('2019-b',(2019,8,15),(2019,7,19),(2019,9,11),(2019,11,6.6)),('2020-b',(2020,8,2),(2020,7,6),(2020,8,30),(2020,10,30.49))]
o=lambda t:dt.date(t[0],t[1],int(t[2])).toordinal()+t[2]%1; rows=[]
for n,c,a,b,e in T9:
    s=(o(b)-o(a))/2; z=(o(e)-o(c))/s; y=lambda t:t[0]+(o(t)-o((t[0],1,1)))/365.25; rows.append((n,z)); print('%s printed %s +- %.1f d, came %.1f d later, %.2f printed errors'%(n,c,s,o(e)-o(c),z))
    F=('M12a','M'+n[2:4],'D16','H',2016.57,2015.656,y(c),s/365.25,y(e),1)
    m.F=[f for f in m.F if not(f[1]=='M16' and n=='2016-b')]+[F]
P=[f for f in m.F if f[1]!='E27' and f[2]!='Sello' and f[9]]; fin=[f for f in m.F if f[8]]
m.summ(P,'clean list plus Table 9, each eruption one case'); m.summ(fin,'finished cases plus Table 9')
G=[(f[0],'M16')+f[2:] if f[2]=='D16' else f for f in m.F]; m.summ([f for f in G if f[8]],'finished, Table 9 as ONE case'); m.summ([f for f in fin if f[3]!='S'],'finished plus Table 9 without one group of authors')
