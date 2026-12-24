# swap test, still test, epochs; linear marginalisation of the orbit errors (GLS), own code
import json,csv,collections,math
import numpy as np
from scipy.stats import chi2 as X2
from npc_vel import *
def jac(mu,L,t):
    m=vel(mu,t)[0]; J=np.array([(vel(mu+.5*L[:,k],t)[0]-vel(mu-.5*L[:,k],t)[0]) for k in range(7)]).T; return m,J
def test(m,J,v,s,quick=False):
    n=len(v); one=np.ones(n); f=np.linspace(-3,3,241); LL=[]; CH=[]
    A=J@J.T
    def one_(x):
        V=np.diag(s**2)+x*x*A; Vi=np.linalg.inv(V); r=v-x*m; g=(one@Vi@r)/(one@Vi@one); r=r-g; c=r@Vi@r; return -.5*c-.5*np.linalg.slogdet(V)[1]-.5*math.log(one@Vi@one),c
    q0,qp,qm=one_(0.),one_(1.),one_(-1.)
    if quick and max(qp[0],qm[0])-q0[0]<8: return False,max(qp[0],qm[0])-q0[0],0,0,0,0,q0[1]
    for x in f: a,c=one_(x); LL.append(a); CH.append(c)
    LL=np.array(LL); i0=120; ip=160; im=80; sg=1 if LL[ip]>=LL[im] else -1; i1=ip if sg>0 else im; h=f*sg>=0; p=np.where(h,np.exp(LL-LL[h].max()),0); p/=p.sum(); fm=(p*f*sg).sum(); fs=math.sqrt((p*(f*sg-fm)**2).sum()); gain=LL[i1]-LL[i0]; ok=gain>=8 and abs(fm-1)<=2*fs and fs<=.25 and X2.sf(CH[i1],max(n-1,1))>1e-3
    return ok,gain,fm,fs,sg,CH[i1],CH[i0]
if __name__=='__main__':
    el={(r['source_id'],r['solution_type']):r for g in('main','supp') for r in csv.DictReader(open(D+f'el_{g}.csv'))}; B={}
    for t in json.load(open(D+'test_A.json')):
        if t['sid'] not in B or t['sig']>B[t['sid']]['sig']: B[t['sid']]=t
    V=collections.defaultdict(list)
    for a,b in zip(csv.DictReader(open(D+'visits_blind.csv')),csv.DictReader(open(D+'visits_rv.csv'))):
        assert (a['ap'],a['jd'])==(b['ap'],b['jd']); e=F(a['e']); rv=F(b['rv'])
        if 0<e<2 and np.isfinite(rv): V[a['ap']].append((F(a['jd']),rv,sv(e)))
    O={}
    for s,t in B.items():
        r=el.get((s,t['st'])); o=orbit(r) if r else None
        if o is not None and np.isfinite(o[0]).all(): O[s]=o
    print('stars',len(B),'orbits',len(O)); X={}
    for s in O:
        d=np.array(sorted(V[B[s]['ap']])); 
        if len(d)>=3: X[s]=d
    own=collections.Counter(); tot=collections.defaultdict(lambda:[0,0]); per={}
    for s,d in X.items():
        g=groups(d[:,0]); ng=min(g.max()+1,5); mu,L,_=O[s]; m,J=jac(mu,L,d[:,0]); o=test(m,J,d[:,1],d[:,2]); own[bool(o[0])]+=1
        k=[0,0]
        for q in O:
            if q==s: continue
            mu2,L2,_=O[q]; m2,J2=jac(mu2,L2,d[:,0]); sg2=np.sqrt(d[:,2]**2+(J2**2).sum(1)*0); Dq=math.sqrt(max(((m2-m2.mean())**2/d[:,2]**2).sum(),0))
            if Dq<3: continue
            z=test(m2,J2,d[:,1],d[:,2],True); mv=o[6]>25  # does this star move at all?
            k[0]+=1; k[1]+=int(z[0])
            tot[(int(ng),bool(mv))][0]+=1; tot[(int(ng),bool(mv))][1]+=z[0]
        if s in IDS: per[s]=(o,int(g.max()+1),k)
    print('own orbits passing (velocity part only)',dict(own)); 
    for k in sorted(tot): print(f"epochs {k[0]}{'+' if k[0]==5 else ''} star moves {k[1]}: swapped orbits {tot[k][0]}, pass {tot[k][1]} = {100*tot[k][1]/tot[k][0]:.2f} percent")
    for s,nm in zip(IDS,NM): o,ng,k=per[s]; print(f"{nm:13s} epochs {ng} own: pass {o[0]} gain {o[1]:.0f} f {o[2]:.2f}+-{o[3]:.2f} | swapped pass {k[1]}/{k[0]} = {100*k[1]/max(k[0],1):.1f} percent")
    json.dump({s:[per[s][1],per[s][2]] for s in per},open('swap.json','w')); print('RESULT swap')
