"""Chance that T CrB has erupted by a date, from past eruptions alone, given silence until 24 December 2026.   python programs/chances.py   (numpy, scipy; about a minute)"""
import csv,os,math
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from models import *
os.chdir(P); GR=[2027+.25*i for i in range(33)]; ED=[2027.0645,2027.082,2027.126,2027.15,2027.2445,2027.41,2027.67]; TT=sorted(set(GR+ED)); rows=[]; win=[]; sil=[]; var=[]
W=(('24 January to 30 March 2027',2027.0645,2027.2445),('31 January to 16 February 2027',2027.082,2027.126),('late February to late May 2027',2027.15,2027.41),('any of these three',2027.0645,2027.41),('January to August 2027',NOW,2027.67),('until the end of 2027',NOW,2028.0))
TE=(('all seven novae',ALL,False),('four novae of our Galaxy',GAL,False),('all seven, U Sco with 2016.78',ALL,True))
for l,name in enumerate(LAWS):
    for tn,st,u in TE:
        O=[intervals(s,law=l,usco2016=u) for s in st]; g,s=chance(records(l,O)); sil.append((name,tn,s))
        for r in ('A','B','C','mix'): rows+=[[name,tn,r,t,'%.5f'%g[r](t)] for t in TT]; var.append([name,tn,r,'%.4f'%g[r](2028),'%.4f'%g[r](2030),'%.4f'%g[r](2032)])
        for w,a,b in W: win.append([w,name,tn,'%.5f'%(g['mix'](b)-(g['mix'](a) if a>NOW else 0)),'%.5f'%(g['A'](b)-(g['A'](a) if a>NOW else 0))])
        print('%-20s %-30s silent until now A %.3f B %.3f C %.3f | by end 2027 A %.3f mix %.3f C %.3f | by end 2031 A %.3f mix %.3f C %.3f'%(name,tn,s['A'],s['B'],s['C'],*[g[r](t) for t in (2028,2032) for r in ('A','mix','C')]))
    for c in (6,8):
        g,s=chance(records(l,[intervals(x,law=l) for x in ALL],c)); var+=[[name,'all seven, %d cycles from 1217 to 1787'%c,r,'%.4f'%g[r](2028),'%.4f'%g[r](2030),'%.4f'%g[r](2032)] for r in ('C','mix')]
    for x in ALL:
        g,s=chance(records(l,[intervals(y,law=l) for y in ALL if y!=x])); var+=[[name,'without '+x,r,'%.4f'%g[r](2028),'%.4f'%g[r](2030),'%.4f'%g[r](2032)] for r in ('A','C','mix')]
# one common spread for all novae (first law), and no law at all: next interval over the one before (from the log of the independent check)
kn,ks=base.N.copy(),base.S.copy(); q=base.N>55; base.N,base.S=kn[q],ks[q]; g,s=chance(records(0,[intervals(x) for x in ALL])); base.N,base.S=kn,ks; var+=[[LAWS[0],'one common spread',r,'%.4f'%g[r](2028),'%.4f'%g[r](2030),'%.4f'%g[r](2032)] for r in ('A','C','mix')]
for f,h,R in (('chances','law learnt_from record date chance',rows),('windows_2027','window law learnt_from chance_mixture chance_1866_1946_only',win),('variations','law learnt_from record by_end_2027 by_end_2029 by_end_2031',var)): w=csv.writer(open('tables/%s.csv'%f,'w',newline='')); w.writerow(h.split()); w.writerows(R)
csv.writer(open('tables/silence.csv','w',newline='')).writerows([['law','learnt_from','A','B','C']]+[[a,b,*['%.4f'%c[k] for k in 'ABC']] for a,b,c in sil])
F=lambda k,i:[float(v[i]) for v in var if v[2] in k]; print('mixture, every variation: end 2027 %.3f to %.3f, end 2031 %.3f to %.3f'%(min(F(['mix'],3)),max(F(['mix'],3)),min(F(['mix'],5)),max(F(['mix'],5)))); a=['A','B','C','mix']; print('every record, every variation: end 2027 %.3f to %.3f, end 2031 %.3f to %.3f'%(min(F(a,3)),max(F(a,3)),min(F(a,5)),max(F(a,5))))
for w,_,_ in W: m=[float(x[3]) for x in win if x[0]==w]; n=[float(x[4]) for x in win if x[0]==w]; print('%-34s luck, mixture %.4f to %.4f; 1866 and 1946 only %.4f to %.4f'%(w,min(m),max(m),min(n),max(n)))
print('RESULT chances',len(rows),'rows',len(var),'variations',len(win),'windows')
