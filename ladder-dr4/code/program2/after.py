# after the opening: outside claims against each test; red giants in steps of magnitude (Fabricius et al.); quasars near the plane
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lib2 import *
import re as _r
a=open(D+'out_a.txt').read(); b=open(D+'out_b.txt').read(); f=open(D+'out_fin.txt').read(); x=open(D+'out_extra.txt').read(); assert OPEN
g=lambda pat,t: tuple(float(v) for v in _r.search(pat,t,_r.S).groups()); N=r'([+-]?[\d.]+)'
P=g(r'--- DR4 PRIMARY.*?PRIMARY MEAN.*?mean +'+N+r' \+- +'+N,a); FU=g(r'--- DR4 FULL.*?FULL MEAN.*?mean +'+N+r' \+- +'+N,a); G=g(r'DR4 PRIMARY box.*?shift +'+N+r'.*?\+- '+N,b); W=g(r'DR4 PRIMARY weighted.*?shift +'+N+r'.*?\+- '+N,b); L=g(r'with luminosity error: '+N+r' \+- '+N,x); A=g(r'no prior .*?shift +'+N+r' \+- '+N,f); LM=g(r'2021 scale\): '+N+r' \+- '+N,f)
h=math.hypot
if sys.argv[1:]!=['q']:
    print('claim (uas, too large)      '+' '.join(f'{k:>12s}' for k in('giants','giants wtd','own cl. PRIM','own cl. FULL','faint-anchor','free fit','anchor fit')))
    for lab,v,e in (('pulsator paper +14',14,2.),('Ding good +26.7',26.67,9.9),('Ding good G<8 +34.3',34.32,13.04),('Ding all +45.1',45.05,6.78),('Ding G<8 +53.3',53.34,7.61)):
        for tag,ee in (('value taken as exact',0),('with its error',e),('error x 1.91 (their excess width)',1.91*e)):
            if v==14 and ee>2: continue
            T=[(G[0],h(G[1],5)),(W[0],h(W[1],5)),(P[0],h(P[1],5)),(FU[0],h(FU[1],5)),L,A,LM]; print(f'{lab:20s} {tag[:22]:22s}'+' '.join(f'{(v-m)/h(s,ee):10.1f}' for m,s in T))
    import b2
    print('\ngiants, magnitude steps, BP-RP 2.0 to 2.5 and 1.0 to 1.6, 1.6 to 2.0')
    for c0,c1 in((2.,2.5),(1.6,2.),(1.,1.6)):
        for m0,m1 in((6,8),(8,9),(9,10),(10,10.5),(10.5,11.),(11.,11.5)): b2.run(4,(m0,m1,c0,c1),lab=f'BP-RP {c0}-{c1} G {m0}-{m1}')
    from c2 import S4,T21; gg=[F(S4[t['name']]['gmag']) for t in T21 if not t['bad'] and S4.get(t['name']) and np.isfinite(t['pi'])]; print('HST Cepheids: G < 8:',sum(v<8 for v in gg),'G < 6:',sum(v<6 for v in gg),'of',len(gg))
B={}; n=0
for q in sorted(glob.glob(D+'g/qa_*.csv')):
    n+=1
    for r in csv.DictReader(open(q)):
        k=(int(F(r['k'])),min(18,max(17,int(F(r['gb'])))) if F(r['gb'])<19 else 19,int(F(r['lq'])),r['cr']); v=B.setdefault(k,np.zeros(4)); v+=np.array([F(r[c]) for c in('n','sw','swp','sw2p2')])
def s(sel):
    v=sum((v for k,v in B.items() if sel(k)),np.zeros(4)); 
    if v[0]<20: return 'too few'
    m=1000*v[2]/v[1]; return f'{m:+6.1f} +- {1000*math.sqrt(v[3])/v[1]:4.1f} ({int(v[0])})'
T=lambda k:k[3]=='true'; X=lambda k:k[3]!='true'
print('\nquasars, pieces of the sky',n,'; corrected DR4 parallax in uas, weighted mean, error from the scatter; ONLY in_crf4 = true. The table also holds objects outside CRF4: near the plane they are mostly stars, shown last')
for lo,hi in((0,5),(5,10),(10,15),(15,20),(20,30),(30,60),(60,91)): u=lambda k:lo<=k[0]<hi; print(f'|b| {lo:2d}-{hi:2d}','G<18',s(lambda k:T(k) and u(k) and k[1]==17),'| 18-19',s(lambda k:T(k) and u(k) and k[1]==18),'| 19-20',s(lambda k:T(k) and u(k) and k[1]==19),'| G<20',s(lambda k:T(k) and u(k)),'| not in CRF4',s(lambda k:X(k) and u(k)))
for lo,hi in((0,10),(10,20)):
    print(f'|b| {lo}-{hi} by longitude quarter, G<20:',' ; '.join(f'{90*l}-{90*l+90}: '+s(lambda k:T(k) and lo<=k[0]<hi and k[2]==l) for l in range(4)))
print('|b|<10:',s(lambda k:T(k) and k[0]<10),'; |b|<15:',s(lambda k:T(k) and k[0]<15),'; |b|>30:',s(lambda k:T(k) and k[0]>=30))
