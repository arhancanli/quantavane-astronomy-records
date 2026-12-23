"""Third program: check of key B from the first program's saved fits (data/s2v3): is the real limit too lucky, are the odds numbers calibrated, how often is a planted ring wrongly excluded"""
import numpy as np,glob,os,csv,json
H=os.path.dirname(os.path.abspath(__file__)); Z={k:{a:(np.array(b) if a=='lnBnull' else (np.nan if b is None else b)) for a,b in v.items()} for k,v in json.load(open(H+'/../data/shape_odds.json')).items()}
off=set(); 
T={r['id']:r for r in csv.DictReader(open(H+'/../data/targets.csv'))}
off={'rf490d8','rc10931'}; print('set aside',off,[T[i]['pl_name'] for i in off])
use=[i for i in Z if str(Z[i]['kind'])=='cool' and float(Z[i]['sn'])>=20 and float(Z[i]['chi0'])<float(Z[i].get('flat',1e99))]; print('cool usable',len(use))
u=[(i,float(T[i]['pl_orbper']),float(T[i]['ra']),float(T[i]['dec'])) for i in Z]
dup=[(a[0],b[0]) for k,a in enumerate(u) for b in u[k+1:] if abs(a[1]/b[1]-1)<2e-3 and abs(a[2]-b[2])<.01 and abs(a[3]-b[3])<.01]; print('SAME PLANET TWICE among fitted:',[(a,T[a]['pl_name'],round(float(Z[a]['lnB']),2),a in use,b,T[b]['pl_name'],round(float(Z[b]['lnB']),2),b in use) for a,b in dup])
drop=set()
for a,b in dup:
    if a in use and b in use: drop.add(a if b in off or a not in off and Z[b]['sn']>Z[a]['sn'] else b)
print('dropped as second copy',drop)
lb=np.array([0. if i in off else float(Z[i]['lnB']) for i in use]); ff=np.linspace(0,1,2001)
def u95(l): L=np.log(1-ff[:,None]+ff[:,None]*np.exp(l)[None,:]).sum(1); p=np.exp(L-L.max()); c=np.cumsum(p)/p.sum(); return np.interp(.95,c,ff)
print('real limit %.3f'%u95(lb)); rng=np.random.default_rng(1); kp=[k for k,i in enumerate(use) if i not in drop]; print('real limit without second copies (n=%d) %.3f'%(len(kp),u95(lb[kp])))
g=[i for i in use if len(Z[i]['lnBnull'])]; print('planets with quiet stretches',len(g)); real=np.array([lb[use.index(i)] for i in g])
m=np.array([u95(np.array([rng.choice(Z[i]['lnBnull']) for i in g])) for _ in range(2000)]); ur=u95(real); print('real limit on these %.3f; no-ring populations from the quiet stretches: median %.3f, 5-95%% %.3f-%.3f; share as low as the real one %.4f'%(ur,np.median(m),*np.percentile(m,[5,95]),(m<=ur).mean()))
rk=np.array([(np.sum(Z[i]['lnBnull']<r)+.5*np.sum(Z[i]['lnBnull']==r)+.5)/(len(Z[i]['lnBnull'])+1) for i,r in zip(g,real)]); print('rank of the real odds among its own quiet stretches: mean %.3f (0.5 expected, error %.3f), below the lowest %d of %d (expected %.1f), above the highest %d'%(rk.mean(),.289/len(rk)**.5,sum(r<Z[i]['lnBnull'].min() for i,r in zip(g,real)),len(g),sum(1/(len(Z[i]['lnBnull'])+1) for i in g),sum(r>Z[i]['lnBnull'].max() for i,r in zip(g,real))))
nul=np.concatenate([Z[i]['lnBnull'] for i in g]); inj=np.array([float(Z[i]['lnBinj']) for i in g]); inj=inj[inj==inj]
print('mean ln B: real %.2f quiet %.2f planted %.2f; mean B: real %.3f quiet %.3f (should be about 1 without rings)'%(real.mean(),nul.mean(),inj.mean(),np.exp(real).mean(),np.exp(nul).mean()))
print('planted rings n %d: ln B < -1: %d, < -2: %d, < -3: %d (strong evidence AGAINST a ring that is there); > 3: %d; > 5: %d; mean of 1/B %.2f (should be about 1)'%(len(inj),*[(inj<-t).sum() for t in (1,2,3)],(inj>3).sum(),(inj>5).sum(),np.exp(-inj).mean()))
# correct the limit: true share when planted populations are used as calibration
cal=[]
pl=[i for i in g if float(Z[i]['lnBinj'])==float(Z[i]['lnBinj'])]
for f in (0,.05,.09,.1,.15,.2,.25,.3,.4,.5,.6):
    u=[]
    for t in range(1500): r=rng.random(len(pl))<f; u.append(u95(np.array([float(Z[i]['lnBinj']) if a else rng.choice(Z[i]['lnBnull']) for i,a in zip(pl,r)])))
    u=np.array(u); cal.append((f,np.mean(u<=u95(np.array([lb[use.index(i)] for i in pl]))),np.mean(u>=f))); print('true share %.2f: chance of a limit as low as the real one %.4f; limit above truth %.3f; median limit %.3f'%(f,cal[-1][1],cal[-1][2],np.median(u)),flush=True)
# where does the information come from
o=np.argsort(real)[:14]; print('strongest exclusions:',[(T[g[k]]['pl_name'],round(real[k],1),'S/N %.0f'%float(Z[g[k]]['sn']),'quiet med %.1f'%np.median(Z[g[k]]['lnBnull'])) for k in o]); 
print('density prior missing or width>0.4 for',sum(float(Z[i]['slr'])>.4 for i in use),'of',len(use)); hi=[k for k,i in enumerate(use) if float(Z[i]['slr'])>.4]; print('limit from those with a known eccentricity %.3f (n=%d), from the others %.3f'%(u95(np.delete(lb,hi)),len(use)-len(hi),u95(lb[hi])))
print('RESULT keyB done')
# fair calibration: quiet stretches vetted like the real planets (odds above e^5 set to 1), populations with an unexplained ring-like planet do not match "none found"
nv={i:np.where(Z[i]['lnBnull']>5,0.,Z[i]['lnBnull']) for i in pl}; ur=u95(np.array([lb[use.index(i)] for i in pl])); print('FAIR: real limit on these planets %.3f'%ur)
for f in (0,.05,.1,.15,.2,.25,.3,.4):
    a=0;b=0;uu=[]
    for t in range(1500):
        r=rng.random(len(pl))<f; l=np.array([float(Z[i]['lnBinj']) if x else rng.choice(nv[i]) for i,x in zip(pl,r)]); cand=(l>5).sum(); v=u95(np.where(l>5,0,l)); uu.append(v); a+=(v<=ur) and cand==0; b+=cand==0
    print('FAIR true share %.2f: median limit after vetting %.3f; chance of no candidate %.3f; chance of no candidate and a limit as low as the real one %.4f; limit after vetting above the truth %.3f'%(f,np.median(uu),b/1500,a/1500,np.mean(np.array(uu)>=f)),flush=True)
