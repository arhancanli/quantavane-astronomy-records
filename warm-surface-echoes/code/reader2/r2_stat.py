"""Second reader, part 1: own stack and own CLs from the per-event likelihood rows of program 1 (map/out, map/sealed). Own random numbers, 60000 catalogues, finer handling of sizes."""
import json,glob,os,numpy as np
E=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'+'map/'; AG=np.array([0,.03,.05,.07,.09,.11,.14,.18,.24,.35]); KG=np.arange(-13,35.01,.5); NT=60000
N=sorted(os.path.basename(f)[:-4] for f in glob.glob(E+'out/*.npz')); bg={}; ob={}
KS={'10^-48 (k=-13)':-13,'Planck':0,'1.6e-30 (k=5)':5,'k=4.5':4.5,'k=2':2,'1.6e-8 (k=27)':27}; I=[int(np.argmin(abs(KG-k))) for k in KS.values()]+[97,98]; LAB=list(KS)+['free 15%','distance free']
for n in N:
    a=np.load(E+f'out/{n}.npz'); s=np.load(E+f'sealed/{n}.npz'); bg[n]={f:a[f][I].astype(np.float32) for f in('int+','int-')}; ob[n]={f:s[f][I,0] for f in('int+','int-')}
def limit(T,t,cut=.1):   # T sizes x cat. ; CLs(A)=P(T<=t|A)/P(T<=t|0), log-linear in A between the sizes
    c=np.array([np.mean(x<=t) for x in T]); r=c/max(c[0],1e-9); i=int(np.nonzero(r<=cut)[0][0]) if (r<=cut).any() else None
    if i is None: return np.inf,c[0]
    a,b=np.log(max(r[i-1],1e-5)),np.log(max(r[i],1e-5)); return AG[i-1]+(AG[i]-AG[i-1])*(a-np.log(cut))/(a-b),c[0]
out={}
for f in ('int+','int-'):
    rg=np.random.default_rng(20261224 if f=='int+' else 77)
    for sub,nm in (('all',N),('without GW250114',[n for n in N if 'GW250114' not in n]),('GW250114 alone',[n for n in N if 'GW250114' in n])):
        for j,l in enumerate(LAB):
            T=np.zeros((10,NT),np.float32); t=0.
            for n in nm: T+=bg[n][f][j][:,rg.integers(600,size=NT)]; t+=ob[n][f][j]
            lim,cb=limit(T,t); ex=np.median([limit(T,x)[0] for x in T[0,:300]]); out[f'{f} {sub} {l}']=[float(lim),float(ex),float(cb),float(t)]
            if sub=='all' or l=='Planck': print('%-5s %-17s %-15s limit %.3f noise alone %.3f  P(T<=obs|noise) %.3f T %.3f'%(f,sub,l,lim,ex,cb,t),flush=True)
# the file in the zip
for row in open(os.path.dirname(E[:-1])+'/data/catalogues.csv'):
    c=row.split(',')
    if c[0]=='case': continue
    out.setdefault('zip '+c[0],[[],[],float(c[2])]); out['zip '+c[0]][0].append(float(c[1])); out['zip '+c[0]][1].append(np.array(c[3:],float))
for k in [k for k in out if k[:3]=='zip']: v=out.pop(k); print('%-26s own CLs from the 4000 rows in the zip: %.4f'%(k,limit(np.array(v[1]),v[2])[0]))
json.dump(out,open(os.path.dirname(os.path.abspath(__file__))+'/r2_stat.json','w')); print('RESULT stat done, events',len(N))
