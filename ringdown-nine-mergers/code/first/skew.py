# do wide posteriors sit higher in a relativity-true universe? (median versus width of single-event posteriors)
import sys; sys.path.insert(0,__file__.rsplit('/',1)[0])
import numpy as np,combine as C,json; from scipy.stats import spearmanr
for tag in ('gr','grc'):
    g=C.inj(tag); 
    if not g: continue
    a=np.array([np.percentile(np.load(f)['s'][:,5],[5,50,95]) for v in g.values() for f in v]); w=a[:,2]-a[:,0]; m=a[:,1]; r=spearmanr(w,m); print(tag,len(a),'rank correlation width-median %.2f p=%.1e'%r,'narrow third mean %+.3f, middle %+.3f, wide third %+.3f'%tuple(m[np.argsort(w)[k::1]][:].mean() if 0 else m[np.argsort(w)][i].mean() for k,i in enumerate(np.array_split(np.arange(len(a)),3))))
    rng=np.random.default_rng(0); R=[]; ev=list(g.values())
    for _ in range(2000):
        pick=[np.percentile(0,0) for _ in ()]; idx=rng.choice(len(a),min(31,len(a)),replace=False); R.append(spearmanr(w[idx],m[idx])[0])
    print('  31-event relativity catalogues: rank correlation mean %.2f, 5-95%% %.2f..%.2f, share >=0.53: %.2f'%(np.mean(R),*np.percentile(R,[5,95]),np.mean(np.array(R)>=.53)))
v=json.load(open(C.H+'/data/lvk_table.json')); w=[x[6]+x[7] for x in v]; m=[x[5] for x in v]; print('LVK table',len(v),'rank correlation %.2f'%spearmanr(w,m)[0])
