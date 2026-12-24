# twin test for red dwarfs without the flattering choice of visits: separations PREDICTED from the full orbits of Kounkel 2021 (as the sun-like test does), all visits; and swap rates with many more foreign orbits for the two confirmed stars
import sys,gzip; sys.path.insert(0,'.'); from c3_lib import *
def tsv(f,cols):
    H=None
    for l in open(f):
        if l[0]=='#' or not l.strip(): continue
        a=[x.strip() for x in l.rstrip('\n').split('\t')]
        if H is None: H=a; ix=[H.index(c) for c in cols]; continue
        if a[0].isdigit(): yield [a[i] if i<len(a) else '' for i in ix]
K={a[0]:[F(x) for x in a[2:]] for a in tsv('../data/rv/k21_table1.tsv',['ID','SBn','Per','T0','e','omega','RVel','K1','K2']) if a[1]=='2' and a[2] and a[7] and a[8]}
import pickle; W0=pickle.load(open('../data/wid.pkl','rb')); W={k:W0[k] for k in K if k in W0}   # local file of this lane: jd, model width, measured width, ?, S/N, velocity
raw={}
for l in gzip.open('../data/rv/ap_vis.tsv.gz','rt'):
    if l[:18] in K: x=l.split('\t'); raw.setdefault(l[:18],F(x[8]))
print('pairs with orbit and visits',len(W)); red=[]; 
for k,v in W.items():
    P,T0,e,w,g,k1,k2=K[k]; q=min(k1/k2,k2/k1); te=raw.get(k,math.nan)
    if q<.8 or not te==te: continue
    e=0 if e!=e else min(max(e,0),.95); w=0 if w!=w else math.radians(w); v=np.array(v,float); t=v[:,0]; T0=T0+(2400000 if T0<1e6 else 0); E=ecc(2*np.pi*(t-T0)/P,e); nu=2*np.arctan2(math.sqrt(1+e)*np.sin(E/2),math.sqrt(1-e)*np.cos(E/2)); dv=(k1+k2)*np.abs(np.cos(nu+w)+e*np.cos(w)); red.append((k,te,q,dv,v[:,2]**2-v[:,1]**2,None,v[:,4],P))
print('red pairs (Teff<4000) with orbits',sum(r[1]<4000 for r in red),'all',len(red))
for lim,lab in ((4000,'red <4000 K'),(9999,'all')):
    for lo,hi in ((6,10),(10,16),(16,24),(24,40)):
        b=[]
        for k,te,q,dv,S,nc,sn,P in red:
            j=(dv>=lo)&(dv<hi)&(sn>15)&np.isfinite(S)
            if te<lim and j.any(): b.append(np.nanmax(S[j]))
        b=np.array(b); print(lab,'separation %d-%d km/s: pairs %d'%(lo,hi,len(b)),('extra width^2 median %.0f; below 60: %d, below 105: %d, below 200: %d'%(np.median(b),(b<60).sum(),(b<105).sum(),(b<200).sum())) if len(b) else '')
print('RESULT twin')
