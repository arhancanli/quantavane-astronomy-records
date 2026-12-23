"""Second program with the control planets: size test on 60 cool and 52 hot giants, no code shared with the other programs' likelihoods (own reader, directions one by one, ensemble sampler). Start values from both solutions."""
import csv,math,os,sys,time
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); rng=np.random.default_rng(int(sys.argv[3]) if len(sys.argv)>3 else 77); Z=[(1.24,1.53,.10),(1.53,1.95,1.5),(1.95,2.03,.10),(2.03,2.27,.50)]
T=list(csv.DictReader(open(sys.argv[1] if len(sys.argv)>1 else H+'/../data/planets.csv'))); use=sys.argv[2] if len(sys.argv)>2 else 'both'
T=[r for r in T if use=='both' or r['group']=='cool']; M,Ra,s,FF=(np.array([float(r[k]) for r in T]) for k in ('mass_MJ','radius_RJ','radius_err_rel','flux_earth')); s=np.maximum(s,.02); y=np.log(Ra); cool=np.array([r['group']=='cool' for r in T]); print('planets cool',cool.sum(),'hot',(~cool).sum())
th=(np.arange(720)+.5)/720*2*np.pi
def size(q):
    A=1.
    for r0,r1,t in Z: g=(np.arange(40)+.5)/40*(r1-r0)+r0; vis=(g[:,None]**2*(np.cos(th)**2+q*q*np.sin(th)**2)>1).mean(1); A+=2*q*(1-math.exp(-t/q))*np.sum(g*vis)*(r1-r0)/40
    return .5*math.log(A)
D=[]
while len(D)<300:
    v=rng.normal(size=3); v/=np.linalg.norm(v)
    if math.degrees(math.acos(abs(v[1])))>=20: D.append(size(max(abs(v[2]),.002)))
D=np.array(D); lm=np.log10(M); X=np.c_[np.ones(len(M)),lm,lm**2,np.log10(FF/10)]
def logp(q):
    f,ls=q[0],q[1]
    if f<0 or f>1 or ls<math.log(.01) or ls>math.log(.4): return -np.inf
    S=np.sqrt(math.exp(2*ls)+s*s); r=y-X@q[2:]; l0=-.5*(r/S)**2-np.log(S); c=cool; rc,Sc=r[c],S[c]; g1=(np.exp(-.5*((rc[:,None]-D)/Sc[:,None])**2)).mean(1)/Sc
    return l0[~c].sum()+np.log((1-f)*np.exp(l0[c])+f*g1+1e-300).sum()
c0=np.linalg.lstsq(X,y,rcond=None)[0]; nw=28; w=np.array([np.r_[rng.uniform(0,.2),np.log(.1)+.1*rng.normal(),c0+.02*rng.normal(size=4)] for _ in range(nw)])
for k in range(0,nw,4): w[k,0]=rng.uniform(.8,1); w[k,2]-=.3
l=np.array([logp(q) for q in w]); O=[]; n=16000
for it in range(n):
    for k in range(nw):
        j=rng.integers(nw-1); j+=j>=k; z=(rng.random()*(2**.5-.5**.5)+.5**.5)**2; q=w[j]+z*(w[k]-w[j]); lq=logp(q)
        if math.log(rng.random())<5*math.log(z)+lq-l[k]: w[k],l[k]=q,lq
    if it>=2000 and it%4==0: O.append(w[:,0].copy())
f=np.concatenate(O); h=len(f)//2; print('RESULT second program (%s): median %.3f, 95%% upper limit %.3f, halves %.3f %.3f, share above 0.5 %.4f, draws %d'%(use,np.median(f),np.percentile(f,95),np.percentile(f[:h],95),np.percentile(f[h:],95),(f>.5).mean(),len(f)))
