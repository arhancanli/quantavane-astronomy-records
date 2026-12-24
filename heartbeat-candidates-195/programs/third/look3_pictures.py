"""blind panels: no model, no name. key -> out/key_look.json (hash printed, not to be opened before the marks are hashed)"""
import sys,json,csv,hashlib,numpy as np; H='./'; sys.path.insert(0,H+'check/code'); import refgp as G; from judge import judge
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
O=H+'check/'; R={(r['k'],r['id']):r for r in map(json.loads,open(O+'out/runall.jsonl'))}; rc={r['id']:r for r in csv.DictReader(open(O+'out/recount.csv'))}; assert len(R)==1197,len(R)
seed=int(open(O+'out/seed.txt').read().split()[0]); g=np.random.default_rng(seed+1); by=lambda c: sorted(i for i,r in rc.items() if r['cls_ref']==c); A=by('A'); C=by('C'); al=sorted(rc)
sA=[A[i] for i in g.permutation(len(A))[:40]]; sC=[C[i] for i in g.permutation(len(C))[:20]]; nH=[al[i] for i in g.permutation(len(al))[:60]]; nX=[al[i] for i in g.permutation(len(al))[:60]]
L=[('T','A',i) for i in A]+[('T','B',i) for i in by('B')]+[('T','pending',i) for i in by('pending')]+[('T','C',i) for i in sC]+[('H','null',i) for i in nH]+[('X','null',i) for i in nX]
json.dump(dict(A=sA,C=sC,H=nH[:20],X=nX[:20]),open(O+'out/sample.json','w')); o=g.permutation(len(L)); key={}; NP=35; pages=0
def panel(q,r):
    k=judge(r)[1] or 'c'; p=r.get(k) or r.get('s') or r.get('c'); P,T=p['P'],p['T']; S=G.read(f"{H}search/second/lc/{r['id']}.npz",k,P,6); X=[]
    for t,y,_ in S:
        w=np.ones(len(t),bool)
        for _ in range(3): c=np.polyfit(t[w]-t[0],y[w],1); e=y-np.polyval(c,t-t[0]); w=np.abs(e)<5*1.4826*np.median(np.abs(e))+1e-9
        X.append(np.c_[t,e])
    X=np.concatenate(X); x=(X[:,0]-T)/P; cy=np.floor(x+.5); ph=x-cy; b=np.linspace(-.5,.5,41); M=[]
    for m,u in enumerate(np.unique(cy)):
        z=cy==u; d=np.digitize(ph[z],b)-1; yy=X[z,1]*1e3; bm=np.array([np.median(yy[d==i]) if (d==i).any() else np.nan for i in range(40)]); M.append(bm); q.plot(b[:-1]+.0125,bm,'-',lw=.7,c=plt.cm.tab20(m%20),alpha=.85)
    M=np.array(M); md=np.nanmedian(M,0); q.plot(b[:-1]+.0125,md,'k-',lw=1.9); s=np.nanpercentile(np.abs(M-np.nanmedian(M)),94); c=np.nanmedian(M); q.set_ylim(c-1.4*s,c+1.4*s); q.set_xlim(-.5,.5); q.axvline(0,c='b',lw=.4,ls=':'); return len(M)
import warnings; warnings.filterwarnings('ignore')
for a in range(0,len(o),NP):
    fig,ax=plt.subplots(5,7,figsize=(18.5,12.4)); [x.axis('off') for x in ax.flat]
    for j,n in enumerate(o[a:a+NP]):
        k,c,i=L[n]; key[a+j+1]=[k,c,i]; q=ax.flat[j]; q.axis('on')
        try: m=panel(q,R[(k,i)])
        except Exception as e: m=0; q.set_title('X '+repr(e)[:30],fontsize=6)
        q.set_title(f'{a+j+1}  ({m})',fontsize=9,pad=2); q.tick_params(labelsize=5)
    pages+=1; plt.tight_layout(pad=.35); plt.savefig(O+f'pages/r{pages:02d}.png',dpi=78); plt.close()
json.dump(key,open(O+'out/key_look.json','w')); print('RESULT panels',len(o),'pages',pages,'key sha',hashlib.sha256(open(O+'out/key_look.json','rb').read()).hexdigest())
