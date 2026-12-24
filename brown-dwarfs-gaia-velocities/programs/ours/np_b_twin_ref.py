import sys,os; H='./'; sys.path.insert(0,H+'check2'); os.chdir(H+'check2')
# referee: how large may the chance of a twin be, from REAL pairs only (Kounkel 2021, full orbits), without the lane's Gaussian formula
import json,csv,pickle,math,collections
import numpy as np
from npc_vel import *
def tsv(f,cols):
    H=None
    for l in open(f):
        if l[0]=='#' or not l.strip(): continue
        a=[x.strip() for x in l.rstrip('\n').split('\t')]
        if H is None: H=a; ix=[H.index(c) for c in cols]; continue
        if a[0].isdigit(): yield [a[i] if i<len(a) else '' for i in ix]
# wid.pkl is a local file written by this lane (np_width.py), no foreign pickle
W=pickle.load(open(D+'wid.pkl','rb'))
K={}
for a in tsv(D+'rv/k21_table1.tsv',['ID','SBn','Per','T0','e','omega','RVel','K1','K2']):
    if a[1]=='2' and a[2] and a[7] and a[8]: K[a[0]]=[F(x) for x in a[2:]]
R3=collections.defaultdict(list)
for a in tsv(D+'rv/k21_table3.tsv',['ID','HJD','RVel1','RVel2']):
    if a[0] in K and a[2] and a[3]: R3[a[0]].append((F(a[1]),F(a[2]),F(a[3])))
def pair(o,t):
    P,T0,e,w,g,k1,k2=o; e=0. if not e==e else min(max(e,0),.95); w=0. if not w==w else math.radians(w); E=kep(2*np.pi*(t-T0)/P,e); nu=2*np.arctan2(math.sqrt(1+e)*np.sin(E/2),math.sqrt(1-e)*np.cos(E/2)); c=np.cos(nu+w)+e*math.cos(w); return g+k1*c,g-k2*c
P=[]
for s,o in K.items():
    a=np.array(R3[s])
    if len(a)<5 or s not in W: continue
    t=a[:,0]+(2400000 if a[0,0]<1e6 else 0); v1,v2=pair(o,t); d=min(np.median(abs(a[:,1]-v1)+abs(a[:,2]-v2)),np.median(abs(a[:,2]-v1)+abs(a[:,1]-v2)))
    if d>4: continue
    q=min(o[5]/o[6],o[6]/o[5])
    if q<.85: continue
    w=np.array(W[s],float); k=np.isfinite(w[:,1])&np.isfinite(w[:,2])&(w[:,4]>10); w=w[k]
    if not len(w): continue
    v1,v2=pair(o,w[:,0]);
    if o[5]>o[6]: v1,v2=v2,v1      # 1 = heavier star = smaller amplitude
    dv=abs(v1-v2); wt=(w[:,5]-v1)/np.where(abs(v2-v1)<.5,np.nan,v2-v1); S=w[:,2]**2-w[:,1]**2
    j=(dv>=4)&(dv<=26)
    if j.sum(): P.append((s,q,w[j,0],dv[j],S[j],wt[j],w[j,3]))
print('real pairs with mass ratio above 0.85 and visits at 4 to 26 km/s:',len(P),'stars',sum(len(p[2]) for p in P),'visits')
W.update({k:v for k,v in pickle.load(open(D+'widB.pkl','rb')).items() if k not in W}); r=json.load(open(D+'b_all.json')); IDS=list(r); NM=[r[k]['ap'] for k in IDS]
for k in r: r[k]['g']=[int(x) for x in groups(np.array(r[k]['jd']))]
B={}
for t in json.load(open(D+'test_B.json')):
    if t['sid'] in IDS and (t['sid'] not in B or t['sig']>B[t['sid']]['sig']): B[t['sid']]=t
el={(q['source_id'],q['solution_type']):q for g in('main','supp') for q in csv.DictReader(open(D+f'elB_{g}.csv')) if q['source_id'] in IDS}
mass={q['source_id']:q for q in csv.DictReader(open(D+'elB_mass.csv'))}; out={}
cband=95.
for s,nm in zip(IDS,NM):
    o=r[s]; t=B[s]; mu,L,_=orbit(el[(s,t['st'])]); jd=np.array(o['jd']); rng=np.random.default_rng(3); Y=rng.normal(size=(600,7)); m=np.abs(vel(mu+Y@L.T,jd)); m=np.nanmedian(m,axis=0)
    M1=o['M1']; a1=mu[0]/mu[1]; P_=mu[5]
    # twin solution on the main sequence: l_G = q^5.5, l_H = q^3.5 ; root of the light-centre axis near q=1
    qs=np.linspace(.6,.9995,4000); ar=(M1*(1+qs))**(1/3)*(P_/365.25)**(2/3); be=qs/(1+qs)-qs**5.5/(1+qs**5.5); y=ar*be-a1; i=np.where(np.sign(y[:-1])!=np.sign(y[1:]))[0]; q=qs[i[-1]] if len(i) else np.nan; b=q/(1+q)-q**5.5/(1+q**5.5)
    dv=m/b; w=np.array(W[t['ap']],float); k=[int(np.argmin(abs(w[:,0]-x))) for x in jd]; w=w[k]; ok=np.isfinite(w[:,2])&np.isfinite(w[:,1]); S=w[:,2]**2-w[:,1]**2
    use=ok&(dv>=4); g=np.array(o['g']); eps=sorted(set(g[use]))
    # our statistic: extra width squared per squared separation, epoch by epoch, single-star level 95 taken off
    sl=np.array([np.median(((S-cband)/dv**2)[use&(g==e)]) for e in eps]); de=np.array([np.median(dv[use&(g==e)]) for e in eps]); big=de>=.5*de.max() if len(de) else []
    A=np.median(sl[big]) if len(de) else np.nan; dm=np.median(de[big]) if len(de) else np.nan
    # the same number for real pairs seen at like separations (0.65 to 1.5 times), one value per star
    sel=[];joint=[];vband=0;nv=0; w0=[q/(1+q)-o['f']*b,q/(1+q)+o['f']*b]; hw=2*max(o['sf'],.1)*b
    for p in P:
        j=(p[3]>=.65*min(dm,17))&(p[3]<=1.5*min(dm,17))
        if not j.any(): continue
        a=(p[4][j]-cband)/p[3][j]**2; sel.append(np.median(a)); vv=p[5][j]; inb=np.mean([(min(abs(x-w0[0]),abs(x-w0[1]))<hw) for x in vv if x==x] or [0]); vband+=inb; nv+=1; joint.append(np.mean([(x<=A) and (min(abs(z-w0[0]),abs(z-w0[1]))<hw) for x,z in zip(a,vv) if z==z] or [0]))
    sel=np.array(sel); kk=int((sel<=A).sum()); n=len(sel); pl=F(mass[s]['lowmass_candidate_hrd_proba'])
    out[s]=dict(q=float(q),beta=float(b),dv=float(dm),dvmax=float(dv.max()),A=float(A),k=kk,n=n,pv=vband/max(nv,1),joint=float(np.mean(joint)),plow=pl,neps=len(eps))
    print(f"{nm:13s} twin q {q:.2f} beta {b:.3f} | separation at use {dm:.0f} (max {dv.max():.0f}) km/s, epochs {len(eps)} | width excess/dv2 ours {A:.2f}, real pairs median {np.median(sel):.2f}, as low as ours {kk}/{n} | velocity as ours in {100*vband/max(nv,1):.0f} percent of real pairs, both at once {100*np.mean(joint):.1f} percent | Gaia P(low mass) {pl}")
# light of a faint companion on the main sequence: is there any solution between dark and twin?
json.dump(out,open(D+'b_twin_ref.json','w')); print('RESULT twin',len(out))
