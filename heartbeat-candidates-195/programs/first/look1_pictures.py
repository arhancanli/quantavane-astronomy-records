"""blind picture pages (RULE section 2). key -> pages/key.json, its sha is printed, the file is not to be read before the verdicts are hashed"""
from hbx import *; import hashlib; sys.path.insert(0,H0+'paper'); import analyse as A; A.H=F2.rstrip('/')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R={(r:=json.loads(l))['id']:r for l in open(H0+'results/full/results.jsonl')}; KN=[json.loads(l) for l in open(H0+'results/known.jsonl')]; N1={(r:=json.loads(l))['id']:r for l in open(H0+'results/new.jsonl')}; SC=[json.loads(l) for l in open(F2+'out/scramble.jsonl')]
rng=np.random.default_rng(int.from_bytes(os.urandom(4),'little')); P=[v['id'] for v in verdicts() if v['cls']=='pass']; ok=lambda r: S.verdict(r) is not None and r['id'] and os.path.exists(F2+f"data/lc/{r['id']}.npz")
sc=sorted([r for r in SC if ok(r)],key=lambda r:-S.verdict(r)['z']); top=sc[:30]; rest=[sc[30+i] for i in rng.permutation(len(sc)-30)[:30]]; kn=[r for r in KN if ok(r)]; cat=[c['gaia_dr4_source_id'] for c in csv.DictReader(open(H0+'paper/catalogue.csv')) if c['class']=='A']; ex=[N1[cat[i]] for i in rng.permutation(len(cat))[:40-len(kn)]]
L=[('pass',R[i]) for i in P]+[('scr_top',r) for r in top]+[('scr',r) for r in rest]+[('known',r) for r in kn]+[('ours',r) for r in ex]+[('repeat',R[P[i]]) for i in rng.permutation(len(P))[:20]]; o=rng.permutation(len(L)); key={}; NP=24
print('scrambled available',len(sc),'known',len(kn),'extra',len(ex),'panels',len(L),flush=True)
for a in range(0,len(o),NP):
    fig,ax=plt.subplots(4,6,figsize=(16.5,10.4)); [x.axis('off') for x in ax.flat]
    for j,n in enumerate(o[a:a+NP]):
        k,r=L[n]; key[a+j+1]=[k,r['id'],r.get('orbit_of','')]; v=S.verdict(r); q=ax.flat[j]; q.axis('on')
        try:
            t,ph,g,m,sec,seg,F,full,tide,c=A.fold(r,v); y=(g+m)*1e3; b=np.linspace(-.5,.5,81); d=np.digitize(ph,b)-1; bm=np.array([np.median(y[d==i]) if (d==i).sum()>2 else np.nan for i in range(80)]); q.plot(ph,y,'.',c='.72',ms=1.6); q.plot(F.ph,full*1e3,'r-',lw=.9); q.plot(b[:-1]+.00625,bm,'k.',ms=3.6); lo=min(np.nanmin(bm),full.min()*1e3); hi=max(np.nanmax(bm),full.max()*1e3); z=hi-lo; s=1.4826*np.median(np.abs(g*1e3)); q.set_ylim(lo-max(.12*z,1.5*s),hi+max(.12*z,1.5*s)); q.axvline(0,c='b',lw=.4,ls=':'); q.set_xlim(-.5,.5)
        except Exception as e: q.set_title('X '+repr(e)[:30],fontsize=6)
        q.set_title(f'{a+j+1}',fontsize=10,pad=2); q.tick_params(labelsize=6)
    plt.tight_layout(pad=.4); plt.savefig(F2+f'pages/p{a//NP+1:02d}.png',dpi=72); plt.close()
json.dump(key,open(F2+'pages/key.json','w')); print('RESULT pages',len(range(0,len(o),NP)),'key sha256',hashlib.sha256(open(F2+'pages/key.json','rb').read()).hexdigest())
