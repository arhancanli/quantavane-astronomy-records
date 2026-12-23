"""Do other telescopes see the clock of TESS? Gaia DR4 epoch photometry, DECam (NOIRLab Source Catalog DR2) and SkyMapper DR4.
The frequency and the time of maximum are taken from TESS and are not varied; the only free numbers are a mean for each visit (and a colour for each band) and one sine and one cosine. Control: 4,000 random frequencies between 20 and 60 a day.
Reads data/gaia_epochs.csv and data/ground_epochs.csv, writes results/phase_other.json. usage: python phase_other.py"""
import csv,json,os,sys,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import b_tools as A
f0,T0=30.063216,2460618.94788; tau=2*np.pi; O={}; R=os.path.join(A.H,'..','results','')
def fit(t,y,G,f,w):
    B=np.column_stack([G,np.cos(tau*f*(t-T0)),np.sin(tau*f*(t-T0))])*w[:,None]; c=np.linalg.lstsq(B,y*w,rcond=None)[0]; r=y*w-B@c; C=np.linalg.inv(B.T@B)*(r@r)/max(1,len(t)-B.shape[1]); return r@r,c[-2:],np.sqrt((C[-1,-1]+C[-2,-2])/2)
def test(name,t,y,G,w,sign,seed):
    s0=((y*w-(G*w[:,None])@np.linalg.lstsq(G*w[:,None],y*w,rcond=None)[0])**2).sum(); s1,c,e=fit(t,y,G,f0,w); ct=np.array([1-fit(t,y,G,f,w)[0]/s0 for f in np.random.default_rng(seed).uniform(20,60,4000)]); O[name]=dict(points=len(t),means=G.shape[1],share=1-s1/s0,half_amplitude=float(np.hypot(*c)),error=float(e),phase=float((np.arctan2(sign*c[1],sign*c[0])/tau)%1),as_good=int((ct>=1-s1/s0).sum()),of=4000); print(name,{k:round(v,4) for k,v in O[name].items()},flush=True)
def visits(t,gap):
    o=t.argsort(); g=np.empty(len(t),int); g[o]=np.cumsum(np.r_[0,np.diff(t[o])>gap]); return g
P=list(csv.DictReader(open(A.D+'gaia_epochs.csv')))
for b in ('G','BP','RP'):
    q=[p for p in P if p['band']==b]; t=np.array([float(p['bjd_tdb']) for p in q]); m=np.array([float(p['mag']) for p in q]); g=visits(t,1.5); k=np.array([(g==x).sum()>1 for x in g]); t,m,g=t[k],m[k],g[k]; G=np.column_stack([(g==x)*1. for x in np.unique(g)]); test('Gaia '+b,t,10**(-.4*(m-np.median(m))),G,np.ones(len(t)),1,3)
q=sorted([(float(p['bjd_tdb']),float(p['mag'])) for p in P if p['band']=='G']); t,m=np.array(q).T; med=np.array([np.median(m[max(0,i-5):i+6]) for i in range(len(m))]); test('Gaia G, running median of 11 points',t,10**(-.4*(m-med))-1,np.ones((len(t),1)),np.ones(len(t)),1,2)
P=list(csv.DictReader(open(A.D+'ground_epochs.csv'))); t=np.array([float(p['bjd_tdb']) for p in P]); b=np.array([p['survey']+p['band'] for p in P]); m=np.array([float(p['mag']) for p in P]); e=np.hypot([max(.02 if p['survey']=='DECam' else .03,float(p['e_mag'])) for p in P],.06)
n=np.floor(t-.5-.5); k=np.array([(n==x).sum()>1 for x in n]); t,b,m,e,n=t[k],b[k],m[k],e[k],n[k]; G=np.column_stack([(n==x)*1. for x in np.unique(n)]+[(b==x)*1. for x in np.unique(b)[1:]]); test('DECam and SkyMapper',t,m,G,1/e,-1,4); O['DECam and SkyMapper']['nights']=len(np.unique(n))
json.dump(O,open(R+'phase_other.json','w'),indent=1); print('RESULT phase_other',len(O))
