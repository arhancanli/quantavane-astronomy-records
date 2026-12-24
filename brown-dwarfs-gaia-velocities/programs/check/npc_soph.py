# full (not linear) fit of BD+29 2346: APOGEE + ELODIE/SOPHIE, two free offsets, f free, both signs; also telescope check
import json,collections,csv
import numpy as np
from npc_vel import *
R=json.load(open('raw14.json'))
for k,v in R.items(): print(k,'telescopes',dict(collections.Counter(x[10] for x in v)),'flags',dict(collections.Counter(x[7] for x in v)),end=' ; ')
print()
s='1464103812327049984'; r=json.load(open('vel.json'))[s]; el={(q['source_id'],q['solution_type']):q for f in('main','supp') for q in csv.DictReader(open(D+f'el_{f}.csv')) if q['source_id']==s}; mu,L,_=orbit(el[(s,r['st'])])
h=[l.split('\t') for l in open('soph.tsv').read().splitlines()[3:]]; t=np.array([2400000.5+float(x[3]) for x in h]); y=np.array([float(x[4]) for x in h]); E=np.array([x[2].strip()=='E' for x in h]); a=(~E)&(t<2455900); b=(~E)&(t>2455900)
import npc_vel
def run(fl,use_e=True,seed=1):
    ep=[t[a].mean(),t[b].mean()]+([t[E].mean()] if use_e else []); vv=[y[a].mean(),y[b].mean()]+([y[E].mean()] if use_e else []); T=np.r_[r['jd'],ep]; V=np.r_[r['v'],vv]; S=np.r_[r['sg'],fl,fl,([.08] if use_e else [])]; G=np.r_[np.zeros(len(r['jd'])),np.ones(len(ep))]==1; w=1/S**2
    def lnp2(Y,f,mu,L,t_,v_,s_):
        p=mu+Y@L.T; bad=(p[:,3]<0)|(p[:,3]>.98)|(p[:,5]<.2*mu[5])|(p[:,0]<=0)|(p[:,1]<=0); q=V-np.asarray(f).reshape(-1,1)*vel(p,T); q=q.copy()
        for g in (G,~G): q[:,g]-=((q[:,g]@w[g])/w[g].sum())[:,None]
        return np.where(bad,-1e30,-.5*((q**2)@w)-.5*(Y**2).sum(1)),0
    npc_vel.lnp=lnp2; rng=np.random.default_rng(seed); ch,be=ens(r['sign'],1,mu,L,T,V,S,rng,ns=5000); c2,b2=ens(-r['sign'],1,mu,L,T,V,S,rng,ns=1200); p=mu+ch[:,:7]@L.T; return ch[:,7],be[0],b2[0],p
for fl,e in ((.05,True),(.05,False),(.1,True)):
    out=[run(fl,e,k) for k in (1,2)]; print('SOPHIE floor',fl,'ELODIE used',e,'| f',' ; '.join('%.3f+-%.3f'%(o[0].mean(),o[0].std()) for o in out),'| best ln p %.1f, other sign %.1f'%(out[0][1],out[0][2]),'| P %.0f+-%.0f e %.3f'%(out[0][3][:,5].mean(),out[0][3][:,5].std(),out[0][3][:,3].mean()),flush=True)
print('RESULT soph')
