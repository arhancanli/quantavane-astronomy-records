"""Sample A: two astrometric orbits; and GA: also two velocity orbits with the same periods. -> data/A.csv"""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import *
rng=np.random.default_rng(2); G={r['source_id']:r for r in rows(L+'data/G.csv')}; out=[]; import collections
for r in [r for fn in ('mo.csv','mo_supp.csv') for r in rows(L+'data/'+fn) if r['solution_type']=='OrbitalAlternativeMultiple']:
    a,b=('','2') if f(r['period'])<f(r['period2']) else ('2',''); g=lambda k,s:f(r[k+s]); ge=lambda k,s:f(r[k+s+'_error'])
    P1,P2=g('period',a),g('period',b); e1,e2=g('eccentricity',a),g('eccentricity',b); se1,se2=min(ge('eccentricity',a),.3),ge('eccentricity',b); a1,a2=g('semi_major_axis',a),g('semi_major_axis',b); sa1,sa2=a1/ge('semi_major_axis',a),a2/ge('semi_major_axis',b)
    q=P2/P1; bad=[]
    if not min(sa1,sa2)>=8: bad.append('a')
    if not max(ge('period',a)/P1,ge('period',b)/P2)<=.05: bad.append('eP')
    if not se2<=.15: bad.append('ee')
    if not P2<3300: bad.append('long')
    if any(abs(q/k-1)<.01 for k in (2,3,4,5)): bad.append('harm')
    if any(abs(P2/c-1)<.02 for c in (31.485,62.97,125.94,188.91,182.6,365.25)): bad.append('scan')
    i1,i2,o1,o2,w1,w2=[np.radians(g(k,s)) for k in('inclination','pos_ascending_node','arg_periastron') for s in (a,b)]; cm=lambda d:np.degrees(np.arccos(np.clip(np.cos(i1)*np.cos(i2)+np.sin(i1)*np.sin(i2)*np.cos(d),-1,1)))
    t1,t2=cm(o1-o2),cm(o1-o2+np.pi); ga=0; tilt=np.nan; dw=np.nan
    if r['source_id'] in G:
        v=G[r['source_id']]; ga=int(abs(P1/f(v['Pin'])-1)<.05 and abs(P2/f(v['Pout'])-1)<.15)
    N=3000; pr=np.abs(P2+ge('period',b)*rng.standard_normal(N))/np.abs(P1+ge('period',a)*rng.standard_normal(N)); 
    s2=se2 if np.isfinite(se2) and se2<1 else .3; ea=np.clip(np.abs(e1+(se1 if np.isfinite(se1) else .3)*rng.standard_normal(N)),0,.97); eb=np.clip(np.abs(e2+s2*rng.standard_normal(N)),0,.97); m=10**rng.uniform(-1,np.log10(1.5),N); qi=rng.uniform(.2,1,N)
    d=dict(source_id=r['source_id'],ra=r['ra'],dec=r['dec'],plx=f(r['parallax']),Pin=P1,ein=e1,Pout=P2,eout=e2,see=se2,sa1=sa1,sa2=sa2,a1=a1,a2=a2,i1=np.degrees(i1),i2=np.degrees(i2),O1=np.degrees(o1),O2=np.degrees(o2),w1=np.degrees(w1),w2=np.degrees(w2),tiltA=t1,tiltB=t2,R=q,bad='+'.join(bad),gold=int(not bad),GA=ga)
    for k in ('MA01','EK95','V22'):
        d['x_'+k]=round(float(np.log10(q/Rcrit(k,min(e2,.97),min(e1,.97),.4,.6))),4); x=np.log10(pr/Rcrit(k,eb,ea,m,qi)); d['s_'+k]=round(float((np.percentile(x,84)-np.percentile(x,16))/2),4)
        tm=np.radians(min(t1,t2)); d['xt_'+k]=round(float(np.log10(q/Rcrit(k,min(e2,.97),min(e1,.97),.4,.6,tm))),4)
    out.append(d)
w=csv.DictWriter(open(L+'data/A.csv','w'),fieldnames=list(out[0])); w.writeheader(); w.writerows(out); g=[d for d in out if d['gold']]
print('all',len(out),'gold',len(g),'GA',sum(d['GA'] for d in out),'gold+GA',sum(d['GA'] for d in g),collections.Counter(b for d in out for b in d['bad'].split('+')))
for nm,S in (('gold',g),('GA',[d for d in out if d['GA']]),('silver',[d for d in out if not d['gold']])): x=np.array([d['x_MA01'] for d in S]); print(nm,np.histogram(x,[-9,-.232,-.1,0,.05,.1,.2,.3,.5,.75,1,9])[0],'min tilt median',round(float(np.median([min(d['tiltA'],d['tiltB']) for d in S])),1))
for d in sorted(g,key=lambda d:d['x_MA01'])[:34]: print(d['source_id'],'GA' if d['GA'] else '','P %.3f %.1f R %.2f e %.2f %.3f+-%.3f sa %.0f %.0f tilt %.0f/%.0f plx %.1f | x MA %.3f+-%.3f EK %.3f V22 %.3f V22tilt %.3f'%(d['Pin'],d['Pout'],d['R'],d['ein'],d['eout'],d['see'],d['sa1'],d['sa2'],d['tiltA'],d['tiltB'],d['plx'],d['x_MA01'],d['s_MA01'],d['x_EK95'],d['x_V22'],d['xt_V22']))
