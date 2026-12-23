"""Sample G: Gaia DR4 stars with two velocity orbits. Applies the frozen gold rule, distances to every limit by Monte Carlo. -> data/G.csv"""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import *
rng=np.random.default_rng(1); R=[r for fn in ('mo.csv','mo_supp.csv') for r in rows(L+'data/'+fn) if r['solution_type'] in('SB1SB1','SB2SB1')]; out=[]
for r in R:
    P1,P2=f(r['period']),f(r['period2']); s1,s2=f(r['period_error']),f(r['period2_error']); e1,e2=f(r['eccentricity']),f(r['eccentricity2']); se1,se2=f(r['eccentricity_error']),f(r['eccentricity2_error'])
    e1,e2=[0. if not np.isfinite(x) else x for x in (e1,e2)]; se1,se2=[.02 if not np.isfinite(x) else x for x in (se1,se2)]
    K1,K2=f(r['semi_amplitude_primary']),f(r['semi_amplitude_primary2']); k1=K1/f(r['semi_amplitude_primary_error']); k2=K2/f(r['semi_amplitude_primary2_error']); n=f(r['rv_n_good_obs_primary']); gof=f(r['gof'])
    q=P2/P1; bad=[]
    if min(k1,k2)<8: bad.append('K')
    if s2/P2>.05: bad.append('eP')
    if se2>.15: bad.append('ee')
    if n<30: bad.append('n')
    if r['solution_type']=='SB1SB1' and gof>5: bad.append('gof')
    if any(abs(q/k-1)<.01 for k in (2,3,4,5)): bad.append('harm')
    if any(abs(P2/a-1)<.02 for a in (31.485,62.97,125.94,188.91,182.6,365.25)): bad.append('scan')
    N=4000; pa=np.abs(P1+s1*rng.standard_normal(N)); pb=np.abs(P2+s2*rng.standard_normal(N)); ea=np.clip(np.abs(e1+se1*rng.standard_normal(N)),0,.99); eb=np.clip(np.abs(e2+se2*rng.standard_normal(N)),0,.99); m=10**rng.uniform(-1,np.log10(1.5),N); qi=rng.uniform(.2,1,N)
    d=dict(source_id=r['source_id'],type=r['solution_type'],ra=r['ra'],dec=r['dec'],Pin=P1,ein=e1,Pout=P2,eout=e2,sP2=s2,see=se2,K1=K1,K2=K2,k1=k1,k2=k2,n=n,gof=gof,R=q,bad='+'.join(bad),gold=int(not bad),t1=r['t_periastron'],t2=r['t_periastron2'],w1=r['arg_periastron'],w2=r['arg_periastron2'])
    for k in ('MA01','EK95','V22'):
        x0=np.log10(q/Rcrit(k,e2,e1,.4,.6)); x=np.log10(pb/pa/Rcrit(k,eb,ea,m,qi)); d['x_'+k]=round(float(x0),4); d['s_'+k]=round(float((np.percentile(x,84)-np.percentile(x,16))/2),4)
    out.append(d)
w=csv.DictWriter(open(L+'data/G.csv','w'),fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
g=[d for d in out if d['gold']]; import collections
print('all',len(out),'gold',len(g),collections.Counter(d['type'] for d in g),collections.Counter(b for d in out for b in d['bad'].split('+')))
for nm,S in (('gold',g),('silver',[d for d in out if not d['gold']])):
    x=np.array([d['x_MA01'] for d in S]); s=np.array([d['s_MA01'] for d in S]); print(nm,'hist x_MA01',np.histogram(x,[-9,-.232,-.1,0,.05,.1,.2,.3,.5,.75,1,9])[0],'beyond 2 sig any tilt',np.sum(x+2*s<-.232),'x+2s<0',np.sum(x+2*s<0))
for d in sorted(g,key=lambda d:d['x_MA01'])[:32]: print(d['source_id'],d['type'],'P %.4f %.2f R %.2f e %.3f %.3f+-%.3f K %.1f %.1f k2 %.0f n %d gof %.1f | x MA %.3f+-%.3f EK %.3f V22 %.3f'%(d['Pin'],d['Pout'],d['R'],d['ein'],d['eout'],d['see'],d['K1'],d['K2'],d['k2'],d['n'],d['gof'],d['x_MA01'],d['s_MA01'],d['x_EK95'],d['x_V22']))
