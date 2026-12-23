"""inputs for n3 from the astrometric double orbits. args: mode(scan|real) MAXX NORB NDRAW -> stdout. id = source:tilt(A/B):scale:draw"""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import *
mode,MX,NO,ND=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]); V={r['source_id']:r for r in rows(L+'data/val.csv')}; A=rows(L+'data/A.csv')
M={r['source_id']:r for fn in ('mo.csv','mo_supp.csv') for r in rows(L+'data/'+fn) if r['solution_type']=='OrbitalAlternativeMultiple'}; m1={}
for fn in ('mss.csv','ms.csv'):
    for r in rows(L+'data/'+fn):
        if np.isfinite(f(r['m1'])): m1.setdefault(r['source_id'],f(r['m1']))
S=sorted([r for r in A if r['gold']=='1' and V.get(r['source_id'],{}).get('strict_sample')=='true' and f(r['x_MA01'])<MX],key=lambda r:f(r['x_MA01'])); extra=sys.argv[5:]; S+=[r for r in A if r['source_id'] in extra and r not in S]
print('stars',len(S),'without m1',sum(r['source_id'] not in m1 for r in S),file=sys.stderr)
def orb(r,s,rng,d):
    g=lambda k:f(r[k+s]); e=lambda k:f(r[k+s+'_error']); z=rng.standard_normal(4)*(d>0); P=g('period')+z[0]*e('period'); ec=np.clip(abs(g('eccentricity')+z[1]*min(e('eccentricity'),.3)),0,.95); w=np.radians(g('arg_periastron')); T=g('t_periastron')
    return P,ec,w,(-2*np.pi*T/P)%(2*np.pi),np.radians(g('inclination')),np.radians(g('pos_ascending_node'))
for r in S:
    sid=r['source_id']; o=M[sid]; a,b=('','2') if f(o['period'])<f(o['period2']) else ('2',''); rng=np.random.default_rng(int(sid)%2**31); v=V[sid]
    for opt in 'AB':
        for sc in ([1.] if mode=='real' else [1.1,1.,.95,.9,.85,.8,.75,.7,.65,.6,.5]):
            for d in range(ND):
                P1,e1,w1,M1,i1,O1=orb(o,a,rng,d); P2,e2,w2,M2,i2,O2=orb(o,b,rng,d); m=m1.get(sid,1.); ma,mb=f(v['mass_inner']),f(v['mass_outer']); ma=ma if np.isfinite(ma) else .4*m; mb=mb if np.isfinite(mb) else .5*m
                if opt=='B': O2+=np.pi; w2+=np.pi
                if mode=='scan' and d>0: M2,M1=rng.uniform(0,2*np.pi,2)
                # rotate so that the inner orbit is the reference plane: n3 takes inner in the xy plane with node 0
                def fr(i,O,w): cO,sO,ci,si,cw,sw=np.cos(O),np.sin(O),np.cos(i),np.sin(i),np.cos(w),np.sin(w); p=np.array([cO*cw-sO*sw*ci,sO*cw+cO*sw*ci,sw*si]); n=np.array([sO*si,-cO*si,ci]); return p,np.cross(n,p),n
                p1,q1,n1=fr(i1,O1,w1); p2,q2,n2=fr(i2,O2,w2); B=np.array([p1,q1,n1]); n=B@n2; p=B@p2; q=B@q2; inc=np.arccos(np.clip(n[2],-1,1)); nod=np.arctan2(n[0],-n[1]) if inc>1e-9 else 0.; x=np.array([np.cos(nod),np.sin(nod),0]); w=np.arctan2(np.dot(np.cross(x,p),n),np.dot(x,p))
                print(f'{sid}:{opt}:{sc}:{d}',m,ma,mb,P1,e1,0.,M1,P2*sc,e2,w,M2,np.degrees(inc),np.degrees(nod),NO,0,32 if e1<.3 else 60)
