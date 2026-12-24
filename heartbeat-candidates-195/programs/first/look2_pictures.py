from hbx import *; import hashlib,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R={(r:=json.loads(l))['id']:r for l in open(H0+'results/full/results.jsonl')}; SC={(r:=json.loads(l))['id']:r for l in open(F2+'out/scramble_at_pages.jsonl')}; eye=json.load(open(F2+'out/eye.json')); D={(o:=json.loads(l))['id']:o for l in open(F2+'out/stars.jsonl')}; k1=json.load(open(F2+'pages/key.json'))
L=[('pass',R[i]) for i in eye if eye[i] in 'ye' and D[i]['z']<5 and not D[i]['edom']]+[('scr',SC[i]) for k,i,_ in k1.values() if k.startswith('scr')]; rng=np.random.default_rng(int.from_bytes(os.urandom(4),'little')); o=rng.permutation(len(L)); key={}; NP=35
for a in range(0,len(o),NP):
    fig,ax=plt.subplots(5,7,figsize=(18.5,12.4)); [x.axis('off') for x in ax.flat]
    for j,n in enumerate(o[a:a+NP]):
        k,r=L[n]; key[a+j+1]=[k,r['id']]; v=S.verdict(r); q=ax.flat[j]; q.axis('on'); z=np.load(F2+f"data/lc/{r['id']}.npz"); t,y,sec=z['t'],z[v['nm']].astype(float),z['sec']; cut=np.r_[0,np.nonzero((np.diff(t)>.6)|(np.diff(sec)!=0))[0]+1,len(t)]; X=[]
        for c,d in zip(cut[:-1],cut[1:]):
            if t[d-1]-t[c]<1.5: continue
            g=(t[c:d]>t[c]+.15)&(t[c:d]<t[d-1]-.1); tt,yy=t[c:d][g],y[c:d][g]; w=np.ones(len(tt),bool)
            for _ in range(3): p=np.polyfit(tt[w]-tt[0],yy[w],1); e=yy-np.polyval(p,tt-tt[0]); w=np.abs(e)<5*1.4826*np.median(np.abs(e))+1e-9
            X.append(np.c_[tt,e])
        X=np.concatenate(X); x=(X[:,0]-v['T0'])/v['P']; cy=np.floor(x+.5); ph=x-cy; b=np.linspace(-.5,.5,41); M=[]
        for m,u in enumerate(np.unique(cy)):
            g=cy==u; d=np.digitize(ph[g],b)-1; yy=X[g,1]*1e3; bm=np.array([np.median(yy[d==i]) if (d==i).sum()>=1 else np.nan for i in range(40)]); M.append(bm); q.plot(b[:-1]+.0125,bm,'-',lw=.7,c=plt.cm.tab20(m%20),alpha=.85)
        M=np.array(M); md=np.nanmedian(M,0); q.plot(b[:-1]+.0125,md,'k-',lw=1.8); s=np.nanpercentile(np.abs(M-np.nanmedian(M)),93); q.set_ylim(np.nanmedian(M)-1.5*s,np.nanmedian(M)+1.5*s); q.set_xlim(-.5,.5); q.axvline(0,c='b',lw=.4,ls=':'); q.set_title(f'{a+j+1}  ({len(M)})',fontsize=9,pad=2); q.tick_params(labelsize=5)
    plt.tight_layout(pad=.35); plt.savefig(F2+f'pages/q{a//NP+1}.png',dpi=78); plt.close()
json.dump(key,open(F2+'pages/key2.json','w')); print('RESULT look2 panels',len(o),'pages',-(-len(o)//NP),'key sha',hashlib.sha256(open(F2+'pages/key2.json','rb').read()).hexdigest())
