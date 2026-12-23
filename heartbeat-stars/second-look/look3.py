"""blind pages without a model: 97 inspected stars, their scrambled curves (orbit of another star, fits of the published control run), 30 shifted copies of class A stars, 12 repeats. Key goes to key3.json, only its hash is printed."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[k]='1'
import sys,json,csv,hashlib,numpy as np
W=os.path.dirname(os.path.abspath(__file__))+'/'; H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; sys.path[:0]=[H+'code']; sys.dont_write_bytecode=True
import summary as S, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, warnings; warnings.filterwarnings('ignore')
assert not os.path.exists(W+'key3.json') or 'NEW' in os.environ, 'key3.json exists: a new drawing would replace the key of the marks'
S.Q.update({r['source_id']:r for r in csv.DictReader(open(H+'data/ranked.csv'))})
eye=json.load(open(H+'results/eye.json')); R={(r:=json.loads(l))['id']:r for l in open(H+'results/new.jsonl')}; SC={(r:=json.loads(l))['id']:r for l in open(H+'results/scramble.jsonl')}; cls={r['gaia_dr4_source_id']:r['class'] for r in csv.DictReader(open(W+'catalogue_v2.csv'))}
rng=np.random.default_rng(int.from_bytes(os.urandom(8),'little')); L=[('real',R[i],0.) for i in eye]
rat=lambda a,b: min(abs(a/b/q-1) for q in (1,2,.5,3,1/3))
sc=[SC[i] for i in eye if i in SC and SC[i] and S.verdict(SC[i])]; ok=[r for r in sc if rat(r['P'],R[r['id']]['P'])>.03]; print('scrambled on hand',len(sc),'used',len(ok),'(left out: period within 3% of 1, 2, 3, 1/2, 1/3 of the true one)')
L+=[('scr',r,0.) for r in ok]; A=[i for i in eye if cls.get(i)=='A']
L+=[('shift',R[i],float(rng.uniform(.25,.75))) for i in rng.choice(A,30,replace=False)]; L+=[('again',R[i],0.) for i in rng.choice(list(eye),12,replace=False)]
o=rng.permutation(len(L)); key={}; NP=30
for a in range(0,len(o),NP):
    fig,ax=plt.subplots(5,6,figsize=(18.5,13)); [x.axis('off') for x in ax.flat]
    for j,n in enumerate(o[a:a+NP]):
        k,r,sh=L[n]; v=S.verdict(r); key[a+j+1]=[k,r['id'],round(sh,3)]; q=ax.flat[j]; q.axis('on'); z=np.load(H+f"data/lc/{r['id']}.npz"); t,y,sec=z['t'],z[v['nm']].astype(float),z['sec']; cut=np.r_[0,np.nonzero((np.diff(t)>.6)|(np.diff(sec)!=0))[0]+1,len(t)]; X=[]
        for c,d in zip(cut[:-1],cut[1:]):
            if t[d-1]-t[c]<1.5: continue
            g=(t[c:d]>t[c]+.15)&(t[c:d]<t[d-1]-.1); tt,yy=t[c:d][g],y[c:d][g]; w=np.ones(len(tt),bool)
            for _ in range(3): p=np.polyfit(tt[w]-tt[0],yy[w],1); e=yy-np.polyval(p,tt-tt[0]); w=np.abs(e)<5*1.4826*np.median(np.abs(e))+1e-9
            X.append(np.c_[tt,e])
        X=np.concatenate(X); x=(X[:,0]-v['T0']-sh*v['P'])/v['P']; cy=np.floor(x+.5); ph=x-cy; b=np.linspace(-.5,.5,41); M=[]
        for m,u in enumerate(np.unique(cy)):
            g=cy==u; d=np.digitize(ph[g],b)-1; yy=X[g,1]*1e3; bm=np.array([np.median(yy[d==i]) if (d==i).sum()>=1 else np.nan for i in range(40)]); M.append(bm); q.plot(b[:-1]+.0125,bm,'-',lw=.7,c=plt.cm.tab20(m%20),alpha=.85)
        M=np.array(M); md=np.nanmedian(M,0); q.plot(b[:-1]+.0125,md,'k-',lw=1.8); s=np.nanpercentile(np.abs(M-np.nanmedian(M)),93); q.set_ylim(np.nanmedian(M)-1.6*s,np.nanmedian(M)+1.6*s); q.set_xlim(-.5,.5); q.axvline(0,c='b',lw=.5,ls=':'); q.set_title(f'{a+j+1}  ({len(M)})',fontsize=10,pad=2); q.tick_params(labelsize=5)
    plt.tight_layout(pad=.35); plt.savefig(W+f'page{a//NP+1}.png',dpi=78); plt.close()
json.dump(key,open(W+'key3.json','w')); print('RESULT look3 panels',len(o),'pages',-(-len(o)//NP),'key sha',hashlib.sha256(open(W+'key3.json','rb').read()).hexdigest())
