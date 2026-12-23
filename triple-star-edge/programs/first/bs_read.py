"""results of the precise integrator. lost = unbound, a changed by more than 2, or the inner stars touch (closest approach below 0.0055 AU = 1.2 solar radii)"""
import sys,os,collections; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import *
def rd(n):
    fn=L+'data/nb/'+n; return [(c[0].split(':'),int(c[1]),float(c[2]),float(c[3]),[float(x) for x in c[4:]]) for c in (l.split() for l in open(fn)) if len(c)==11] if os.path.exists(fn) else []
def fate(d): return 'touch' if d[4][6]<.0055 else 'broken' if d[1]>0 else 'kept'
A={r['source_id']:r for r in rows(L+'data/A.csv')}
D=rd('d6.out')
if D:
    T=collections.defaultdict(list); [T[(d[0][0],d[0][1])].append(d) for d in D]; W={r['source_id']:r for r in csv.DictReader(open(L+'data/ga_tilt.csv'))}; ok=no=both=none=0; okb=0
    for s in dict.fromkeys(k[0] for k in T):
        if (s,'B') not in T: continue
        k={o:np.mean([fate(d)=='kept' for d in T[(s,o)]]) for o in 'AB'}; b={o:np.mean([d[1]==0 for d in T[(s,o)]]) for o in 'AB'}; c=W[s]['choice']; u=[o for o in 'AB' if k[o]>=.5]
        if len(u)==1: ok+=u[0]==c; no+=u[0]!=c
        elif len(u)==2: both+=1
        else: none+=1
        print('  ',s,'x',W[s]['x'],'tilts %.0f/%.0f'%(float(W[s]['tiltA']),float(W[s]['tiltB'])),'velocities',c,'| A',[fate(d) for d in T[(s,'A')]],'B',[fate(d) for d in T[(s,'B')]],'life of the lost',[int(d[2]) for o in 'AB' for d in T[(s,o)] if d[1]>0])
    print('TILT CONTROL agree %d disagree %d both survive %d none %d'%(ok,no,both,none))
for nm in ('d5','ds','d7'):
    D=rd(nm+'.out'); T=collections.OrderedDict(); [T.setdefault((d[0][0],d[0][1]),[]).append(d) for d in D]; one=two=0; Q=collections.defaultdict(dict)
    if D: print('---',nm,'runs',len(D),'worst dE of kept %.0e'%max([d[3] for d in D if fate(d)=='kept'] or [0]))
    for (s,o),q in T.items():
        c=collections.Counter(fate(d) for d in q); Q[s][o]=c['kept']/len(q); a=A[s]; t=6. if o=='F' else float(a['tilt'+o]); lost=[d[2] for d in q if d[1]>0]
        print(s,o,'tilt %3.0f x %s'%(t,a['x_MA01']),dict(c),('median life %.0f orbits = %.0f yr'%(np.median(lost),np.median(lost)*float(a['Pout'])/365.25)) if lost else '','closest %.4f AU'%min(d[4][6] for d in q))
    if nm=='ds': print('stars',len(Q),'exactly one tilt survives',sum((v.get('A',0)>=.5)!=(v.get('B',0)>=.5) for v in Q.values() if len(v)==2),'both',sum(v.get('A',0)>=.5 and v.get('B',0)>=.5 for v in Q.values()),'none',[s for s,v in Q.items() if max(v.values())<.5]); w=csv.writer(open(L+'data/tilt_by_stability.csv','w')); w.writerow('source_id tiltA tiltB keptA keptB'.split()); w.writerows((s,A[s]['tiltA'],A[s]['tiltB'],v.get('A'),v.get('B')) for s,v in Q.items())
D=rd('dl.out')
if D:
    old={}
    for l in open(L+'data/nb/scan.out'): c=l.split(); old[c[0]]=c[1]=='0'
    K=[(fate(d)=='kept',old[':'.join(d[0])]) for d in D]; print('OWN LIMITS: precise against fast scheme, same runs',len(K),'same fate %.2f; kept precise %.2f fast %.2f'%(np.mean([a==b for a,b in K]),np.mean([a for a,b in K]),np.mean([b for a,b in K]))); 
    for sc in ('0.9','0.85','0.8','0.75','0.7'): q=[fate(d)=='kept' for d in D if d[0][2]==sc]; print('   outer period x',sc,'kept %.2f of %d'%(np.mean(q) if q else np.nan,len(q)))
