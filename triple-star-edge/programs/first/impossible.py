"""published Gaia DR4 double solutions that no three-body system can follow: below the most lenient limit (smallest of MA01, V22, EK95 over all tilts) by 2 sigma"""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import *
rng=np.random.default_rng(6); N=2000; inc=np.radians(np.arange(0,181,15)); V={r['source_id']:r for r in rows(L+'data/val.csv')}; out=[]
def test(P1,s1,P2,s2,e1,se1,e2,se2):
    if not all(np.isfinite([s1,s2,se1,se2])) or se2>1 or se1>1: return None
    p1=np.abs(P1+s1*rng.standard_normal(N)); p2=np.abs(P2+s2*rng.standard_normal(N)); a=np.clip(np.abs(e1+se1*rng.standard_normal(N)),0,.97); b=np.clip(np.abs(e2+se2*rng.standard_normal(N)),0,.97); m=10**rng.uniform(-1,np.log10(1.5),N)
    lim=np.min([[Rcrit(k,b,a,m,.6,i) for i in inc] for k in ('MA01','V22','EK95')],axis=(0,1)); x=np.log10(p2/p1/lim); return np.percentile(x,[2.5,50,97.5])
import collections; c=collections.Counter(); t=collections.Counter()
for fn in ('mo.csv','mo_supp.csv'):
    for r in rows(L+'data/'+fn):
        ty=r['solution_type']
        if ty not in('SB1SB1','SB2SB1','OrbitalAlternativeMultiple'): continue
        a,b=('','2') if f(r['period'])<f(r['period2']) else ('2',''); g=lambda k,s:f(r[k+s]); e=lambda k,s:(lambda z: z if np.isfinite(z) else .02)(f(r[k+s+'_error'])); n0=lambda z:0. if not np.isfinite(z) else z
        q=test(g('period',a),e('period',a),g('period',b),e('period',b),n0(g('eccentricity',a)),e('eccentricity',a),n0(g('eccentricity',b)),e('eccentricity',b)); st=ty+(' strict' if V.get(r['source_id'],{}).get('strict_sample')=='true' else ''); 
        if ty[:2]=='SB': st=ty+(' K2/err>=8' if g('semi_amplitude_primary','2')/e('semi_amplitude_primary','2')>=8 else ' K2/err<8')
        t[st]+=1
        if q is not None and q[2]<0: c[st]+=1; out.append(dict(source_id=r['source_id'],type=ty,group=st,Pin=g('period',a),Pout=g('period',b),eout=g('eccentricity',b),x_low=round(q[0],3),x=round(q[1],3),x_high=round(q[2],3)))
w=csv.DictWriter(open(L+'data/impossible.csv','w'),fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
print('impossible at 2 sigma:',len(out)); [print('  %-40s %d of %d = %.1f%%'%(k,c[k],t[k],100*c[k]/t[k])) for k in t]
E=[r for r in rows(L+'data/E.csv')]; lim=lambda r:min(Rcrit(k,min(f(r['eout']),.97),0.,.4,.6,i) for k in('MA01','V22','EK95') for i in inc); b=sum(f(r['R'])<lim(r) for r in E); print('eclipse period x velocity orbit, R>2.2: impossible (no errors) %d of %d'%(b,len(E)))
for o in out:
    if 'strict' in o['group']: print(o)
