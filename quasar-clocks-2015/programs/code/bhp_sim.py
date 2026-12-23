"""N3 and H1: whole synthetic classes on the real dates. usage: bhp_sim.py ROUNDS. Only the DATES of the candidates' new data are used."""
import sys,json,time,os,numpy as np; sys.path.insert(0,'code'); _a=sys.argv; sys.argv=['x','none']; import bhp_core as c, bhp_new as nw, bhp_eval as ev; sys.argv=_a
E,Z,S=ev.E,ev.Z,ev.S; ROUNDS=int(sys.argv[1]); USE=sys.argv[2] if len(sys.argv)>2 else 'GZ'; o='data/sim_out.json' if USE=='GZ' else 'data/sim_out_%s.json'%USE; res=json.load(open(o)) if __import__('os').path.exists(o) else {}
def bestsine(t,Y,k,Pmax):
    """Y (N,M). returns best stat, P index, coefficients; unweighted LS, zero points free"""
    T=np.ptp(t); Ps=1/np.linspace(1/Pmax,1/600.,45); H0=c.offs(k); q0,_=np.linalg.qr(H0); R0=((Y-q0@(q0.T@Y))**2).sum(0); best=np.zeros(Y.shape[1]); ip=np.zeros(Y.shape[1],int); t0=t.mean()
    for i,P in enumerate(Ps):
        x=2*np.pi*(t-t0)/P; q,_=np.linalg.qr(np.c_[H0,np.cos(x),np.sin(x)]); f=1-((Y-q@(q.T@Y))**2).sum(0)/R0; m=f>best; best[m]=f[m]; ip[m]=i
    return best,Ps[ip],t0
def finefit(t,y,k,P0):
    b=None; t0=t.mean()
    for P in P0*np.linspace(.88,1.12,25):
        x=2*np.pi*(t-t0)/P; H=np.c_[c.offs(k),-np.cos(x),-np.sin(x)]; p,r,_,_=np.linalg.lstsq(H,y,rcond=None); r=((y-H@p)**2).sum()
        if b is None or r<b[0]: b=(r,P,p[-2],p[-1])
    _,P,a,bb=b; tm=t0+np.arctan2(bb,a)*P/(2*np.pi); return P,tm,np.hypot(a,bb)
for rd in range(ROUNDS):
    for law in ('drw','steep','sine'):
        key=f'{law}{rd}'
        if key in res: continue
        rng=np.random.default_rng([rd,dict(drw=1,steep=2,sine=3)[law]]); R=[]; t00=time.time(); st=[];Rt=[]
        for n in ev.IDS:
            sid=S['G15_%03d'%n]; oo=[x for x in sid['oid'] if x]
            if oo and not os.path.exists('data/ztf/%s.csv'%oo[0]): fl=sorted(os.listdir('data/ztf')); oo=[fl[(n*7)%len(fl)][:-4]]   # dates only: borrowed from a curve already on disk
            d=nw.load(sid['gid'],oo,USE)
            if d is None or len(d[0])<15: continue
            tn,_,en,kn,gn=d; to,yo,ko=c.old(n); m=np.zeros(len(tn),bool)
            for u in np.unique(kn): i=np.where(kn==u)[0]; m[i[::2 if len(i)>60 else 1]]=True
            tn,en,kn,gn=tn[m],en[m],kn[m],gn[m]; T=np.r_[to,tn]; A=E[n]['A_d']
            s=.12*np.exp(.35*rng.standard_normal()); tau=250*(1+Z[n])*np.exp(.7*rng.standard_normal()); M=2000 if law!='sine' else 200
            Kc=c.cov(T,s,tau) if law!='steep' else c.cov(T,s,1.5*tau,'steep'); L=np.linalg.cholesky(Kc+1e-6*np.eye(len(T))); W=.03
            Yo=(L[:len(to)]@rng.standard_normal((len(T),M)).astype(float)) if False else None
            z=rng.standard_normal((len(T),M)); Yo=L[:len(to),:len(to)]@z[:len(to)]+W*rng.standard_normal((len(to),M)); wt=np.zeros(len(T)); Pt=pt=None
            if law=='sine': Pt=E[n]['P_drawn']; pt=rng.uniform(0,2*np.pi); sg=-A*np.cos(2*np.pi*T/Pt-pt); Yo=Yo+sg[:len(to),None]; wt=sg
            f,Pp,_=bestsine(to,Yo,ko,np.ptp(to)/1.5); j=int(np.argmax(f)) if law!='sine' else int(np.argsort(f)[int(rng.integers(100,200))]); st.append(f[j])
            yo_=Yo[:,j]; yn=(L[len(to):]@z[:,j])+wt[len(to):]+np.hypot(en,.01)*rng.standard_normal(len(tn))
            P,tm,Af=finefit(to,yo_,ko,Pp[j]); D,_=c.draws(to,yo_,ko,Z[n],P,tm,rng,120,fast=True); nz=c.fitnoise(tn,yn,en,kn,gn,Z[n],fast=True)
            for q in c.seg_ab(tn,yn,en,kn,gn,nz,P,tm):
                if q: R.append((n-1,q['ab'],q['C'],Af,c.kappa(D,q['t'],P,tm)))
        Q=c.pack(R); res[key]=dict(F=float(c.share(R)),n1w=float(c.null1(Q,3000,rng,111).std()),n=len(np.unique(Q[:,0])),kap=float(Q[:,7].mean()),A=float(np.median(Q[:,6])),stat=float(np.median(st))); json.dump(res,open(o,'w'),indent=0); print(key,{k:round(v,3) for k,v in res[key].items()},'%.0f s'%(time.time()-t00),flush=True)
for law in('drw','steep','sine'): x=[v['F'] for k,v in res.items() if k.startswith(law)]; print('RESULT',law,'rounds',len(x),'F mean %.3f spread %.3f'%(np.mean(x),np.std(x)))
