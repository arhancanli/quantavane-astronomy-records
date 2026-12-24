import sys,importlib.util,io,contextlib,itertools,math,numpy as np
sys.argv=['x','none']; sp=importlib.util.spec_from_file_location('tr',__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'check_main.py')); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
from math import comb
# exact resampling probability that K falls to 0.78 or below, finished cases only (needs 5 or more of 7 draws from the two cases inside)
print('finished only: chance that a resampled K is 0.78 or less: %.4f (the lower 2.5 per cent end jumps from 0.78 to 1.22 at 0.025)'%sum(comb(7,k)*(2/7)**k*(5/7)**(7-k) for k in (5,6,7)))
O=[m.E[k][0] for k in m.E]; G=[m.E[k][0] for k in m.GAL]; t0=1946.107; NOW=m.NOW
def mixf(mod,o,extra=(7,570.08),q=(.5,.25,.25)):
    M=[m.Next([79.74],o,mod),m.Next([79.74,78.39],o,mod),m.Next([79.74,78.39],o,mod,extra=extra)]; s=[x.sf(NOW-t0) for x in M]; w=[a*b for a,b in zip(q,s)]; W=sum(w); return lambda t:sum(a*(1-x.sf(t-t0)/b) for a,x,b in zip(w,M,s))/W
for lab,o in (('all',O),('Galactic',G)):
    for n in (6,7,8):
        f=mixf('ig',o,(n,570.08)); print(lab,'cycles 1217 to 1787 =',n,'by 2028 %.3f by 2030 %.3f by 2032 %.3f'%(f(2028),f(2030),f(2032)))
    for q in ((1,0,0),(.8,.1,.1),(.34,.33,.33)): f=mixf('ig',o,q=q); print(lab,'weights',q,'by 2028 %.3f by 2030 %.3f by 2032 %.3f'%(f(2028),f(2030),f(2032)))
# record A, all novae, share of past next/previous ratios above 1.0142
r=[]
for k in m.E:
    v=m.E[k][0]
    if k=='USco': r+=[(1/4,b/a) for a,b in ((10.38,7.89),(7.89,11.79),(11.79,10.92),(10.92,12.35))]
    else: x=[b/a for a,b in zip(v[:-1],v[1:])]; r+=[(1/len(x),y) for y in x]
print('raw count: next interval longer than 1.0142 times the last one: %d of %d; star-weighted %.2f'%(sum(y>1.0142 for _,y in r),len(r),sum(w for w,y in r if y>1.0142)/sum(w for w,_ in r)))
# coverage of the coming years by printed, still open windows (one printed error or window), own list
Wn=[('K46',2026,2028),('L20 +-3',2023,2029),('Schneider +Sello width',2027.082,2027.126),('Schneider Sep 2027',2027.704,2027.748),('Sello',2027.0645,2027.2445),('BG',2027.15,2027.41),('Pei list Feb-Mar',2027.104,2027.225)]
g=np.arange(NOW,2032,.001); cov=np.zeros(len(g),bool)
for n,a,b in Wn: cov|=(g>=a)&(g<=b)
nar=np.zeros(len(g),bool)
for n,a,b in Wn[2:]: nar|=(g>=a)&(g<=b)
print('years covered until 2032: all open windows %.2f of %.2f, narrow ones %.2f'%(cov.sum()*.001,2032-NOW,nar.sum()*.001))
