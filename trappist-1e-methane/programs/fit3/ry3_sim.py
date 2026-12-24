"""Expected agreement of the three programs. Invented light curves: flat transits of e and b (no gas, no star), plus the real residuals of every visit (all channels and H-alpha together) shifted in time by a random amount. Every realisation goes through programs 1, 2 and 3."""
import os,sys,json,pickle,time; sys.dont_write_bytecode=True; C2=os.path.dirname(os.path.abspath(__file__))+'/'; sys.path[:0]=[C2,C2+'../code/']; os.chdir(C2+'..')
import numpy as np, ry3_fit as F, ry3_run as R, glob
V,ld,sig=pickle.load(open(C2+'prep.pkl','rb')); WL=R.WL; os.makedirs(C2+'syn/data/lc',exist_ok=True)
if not os.path.exists(C2+'syn/data/agol'): os.symlink(F.R0+'data/agol',C2+'syn/data/agol')
g=np.zeros((35,2)); DD=[{} for _ in V]
for c in range(35):
    lab,x,C,par,zs,(gg,_)=F.depths(V,[d['y'][:,c] for d in V]); g[c]=gg
    for i,l in enumerate(lab): [q for q,d in zip(DD,V) if d['v']==l[0]][0].setdefault(l[1],np.zeros(35))[c]=x[i]
RES=[]
for d,dd in zip(V,DD):
    t=d['t']; m=np.zeros((len(t),35)); s0=np.zeros(len(t))
    for p,q,D in zip(d['pl'],d['T0'],d['D']):
        s=F.sh(t,p,q,ld['c'],ld['a']); l1=(F.sh(t,p,q,ld['c']+.02,ld['a'])-F.sh(t,p,q,ld['c']-.02,ld['a']))/.04; l2=(F.sh(t,p,q,ld['c'],ld['a']+.03)-F.sh(t,p,q,ld['c'],ld['a']-.03))/.06
        dep=D+dd[p]*1e-6 if p in dd else D*np.ones(35)      # dd = departure of the channel from white
        m+=np.log1p(-(dep[None]*s[:,None]+D/.005*(l1[:,None]*g[None,:,0]+l2[:,None]*g[None,:,1])*1e-6)); s0+=np.log1p(-D*s)
    y=np.log(d['f'])-m; tau=(t-t.mean())*24; X=np.c_[np.ones(len(t)),tau]; b=np.linalg.lstsq(X,y,rcond=None)[0]; r=y-X@b; h=np.log(d['ha']); hb=np.linalg.lstsq(X,h,rcond=None)[0]; fs=sorted(glob.glob(f"data/lc/jw{d['v']}001_*.npz")); N=np.median(np.concatenate([np.load(f)['N'] for f in fs]),0); RES.append((t,X@b,r,X@hb,h-X@hb,s0,N,np.load(fs[0])['ed']))
Z={n:F.weights(R.TT[n],WL,sig) for n in (R.CH,R.CO)}; out=json.load(open(C2+'sim.json')) if os.path.exists(C2+'sim.json') else []
for k in range(len(out),int(sys.argv[1])):
    t0=time.time(); rs=np.random.default_rng(900+k)
    for d,(t,b,r,hb,hr,s0,N,ed) in zip(V,RES):
        n=len(t); K=int(rs.integers(80,n-80)); f=np.exp(b+np.roll(r,K,0)+s0[:,None]); i0=int(np.argmin(abs(ed-1.65))); FF=np.ones((n,len(ed))); 
        for c in range(35): FF[:,i0+2*c]=FF[:,i0+2*c+1]=f[:,c]/(N[i0+2*c]+N[i0+2*c+1])
        FF[:,-1]=np.exp(hb+np.roll(hr,K)+s0*1.); np.savez(C2+f"syn/data/lc/jw{d['v']}001_x-seg001.npz",t=t+49999.5,F=FF,N=np.tile(N,(n,1)),E=FF*0,ed=ed)
    os.chdir(C2+'syn'); import rocky_lc as L1, rocky_second as S2; L1.AG=F.AG; e,wl=L1.edges(2); q=L1.fit(L1.VIS,e,wl,verbose=False); rec={}
    for i,v in enumerate(q['e']): rec[f'P1|{v}|4']=[float(w@q['D'][:,i]) for w in Z.values()]
    for i,v in enumerate(q['b']): rec[f'P1|{v}|1']=[float(w@q['D'][:,len(q['e'])+i]) for w in Z.values()]
    for v in F.VIS:
        for p in (4,1):
            a=S2.colour(v,p)
            if a is not None: rec[f'P2|{v}|{p}']=[float(w@a[0]) for w in Z.values()]
    os.chdir(C2+'..'); V3,_=F.prepare(ldin=ld,src=C2+'syn/data/lc/')
    X=[F.depths(V3,R.series(V3,w)) for w in Z.values()]
    for i,l in enumerate(X[0][0]): rec[f'P3|{l[0]}|{l[1]}']=[float(x[1][i]) for x in X]
    out.append(rec); json.dump(out,open(C2+'sim.json','w')); print('realisation',k,'values',len(rec),round(time.time()-t0),'s',flush=True)
print('RESULT simulation',len(out))
