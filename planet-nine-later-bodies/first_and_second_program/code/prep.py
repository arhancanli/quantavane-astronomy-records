import sys; sys.path.insert(0,'code')
from p9lib import *
import warnings; warnings.filterwarnings('ignore')
# self test: 2000 random round trips
rng=np.random.default_rng(1); n=2000; el=(rng.uniform(30,900,n),rng.uniform(0,.95,n),rng.uniform(.01,2,n),rng.uniform(-3,3,n),rng.uniform(-3,3,n),rng.uniform(-3,3,n)); b=sv2el(*el2sv(*el,K2),K2)
print('round trip worst',[float(np.max(np.abs(np.remainder(x-y+np.pi,2*np.pi)-np.pi if k>1 else (x-y)/x))).__format__('.1e') for k,(x,y) in enumerate(zip(el,b))])
R=load(); out=[]; bad=0
for r in R:
    d=desig(r)
    if not d or not np.isfinite(fl(r['H'])): bad+=1; continue
    el=bary(r); jd=desig_date(d); p=at(el,jd)
    out.append(dict(name=d,H=fl(r['H']),el=[float(x) for x in el],jd=jd,arc=fl(r['data_arc']),n=int(r['n_obs_used'] or 0),cc=r['condition_code'],sa=fl(r['sigma_a']),last=r['last_obs'],first=r['first_obs'],V=float(fl(r['H'])+5*np.log10(p['r']*p['D'])),**{k:float(x) for k,x in p.items()}))
json.dump(out,open('data/prep.json','w')); print('rows',len(R),'kept',len(out),'dropped',bad)
S=sorted([o for o in out if o['el'][0]>140 and o['el'][0]*(1-o['el'][1])>37 and o['arc']>200],key=lambda o:o['name'])
for o in S: a,e=o['el'][:2]; print('%-11s abar=%.0f q=%.2f i=%.0f arc=%d cc=%s sa/a=%.3f V=%.1f r=%.0f lat=%.0f |f|=%.0f'%(o['name'],a,a*(1-e),np.degrees(o['el'][2]),o['arc'],o['cc'],o['sa']/a,o['V'],o['r'],np.degrees(o['lat']),abs(np.degrees(o['f']))))
