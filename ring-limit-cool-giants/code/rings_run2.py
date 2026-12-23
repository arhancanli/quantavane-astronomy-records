"""Stage 2: ring fits, quiet stretches, planted rings (RULE.md key B). usage: rings_run2.py SIGMA_STAR SHIFT WHICH(phot|spec|mean) part nparts [ids]  -> data/s2/<id>.npz"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,json,time,ringfit as F,ringprep as Q,ringlib as R; from rings_run1 import S,ld
SS,SH,WH,part,npart=float(sys.argv[1]),float(sys.argv[2]),sys.argv[3],int(sys.argv[4]),int(sys.argv[5]); want=sys.argv[6:]; D1=os.environ.get('S1','data/s1'); OUT=os.environ.get('S2','data/s2'); os.makedirs(OUT,exist_ok=True)
SIZES=(1.5,1.75,2.0,2.27,2.7,3.2); Q6=np.linspace(1/12,11/12,6); D6=np.radians(np.arange(-75,90,30.)); W6=F.weights(QS=Q6,nd=6)
def star(r):
    a=np.log(1.41*r.mass_flame/r.radius_flame**3); b=np.log(1.41*r.mass_flame_spec/r.radius_flame_spec**3); return {'phot':a if a==a else b,'spec':b if b==b else a,'mean':np.nanmean([a,b])}[WH]+SH
def prior(r,rng):
    lr=star(r); 
    if not lr==lr: return None,9.
    if r.kind=='hot' and not (r.ecc==r.ecc and r.ecc>.02): return lr,SS
    if not r.ecc==r.ecc: return lr,float(np.hypot(SS,.5))
    es=max(np.nanmean([abs(r.ecc_lo),abs(r.ecc_hi)]) if (r.ecc_lo==r.ecc_lo or r.ecc_hi==r.ecc_hi) else .05,.01); e=np.abs(rng.normal(r.ecc,es,4000)).clip(0,.95); w=np.radians(rng.normal(r.om,max(r.om_e if r.om_e==r.om_e else 15.,2.),4000)) if r.om==r.om else rng.uniform(0,2*np.pi,4000)
    d=3*np.log((1+e*np.sin(w))/np.sqrt(1-e*e)); return lr+float(np.median(d)),float(np.hypot(SS,np.std(d)))
def lB(dchi,W=F.WG): return float(np.log(np.sum(W*np.exp(-.5*np.clip(dchi,-600,9.)))))
def run(r):
    s=json.load(open(D1+f'/{r.id}.json')); 
    if not s['n']: return None
    rng=np.random.default_rng(int(r.id[1:],16)); L=dict(np.load(f'data/lc/{r.id}.npz')); T=s['T14']; ttv={int(a):b for a,b in s['ttv'].items()}; P=r.pl_orbper; u=ld(r.Te,r.src)
    O,_,n,W=Q.prep(L,r,ttv=ttv,T14=T); C=F.Curve(Q.fold(O,T),P,T,W); lr,slr=prior(r,rng); pr=F.Prior(u,lr,slr); pb=F.bare(C,s['p'],pr)[0]
    mod=lambda p,N,sc: (lambda y0: (lambda x,cad: np.interp(x,C.x,y0,1,1)))(1-R.raw(*R.path(C.x,P,p[1],p[2]),np.exp(p[0])/sc,p[3],p[4],N))
    offs=[]; o=W+.62*T+.03
    while o<=3.2-.3*W: offs+=[o,-o]; o+=1.5*W
    offs=offs[:8]; quiet=[]; bw=max(4/1440,T/90); key=lambda G: {(gi,int(np.floor(x/bw))):(y,e) for gi,g in [(0 if q[3]<np.hypot(3.7/1440,bw) else (1 if q[3]<np.hypot(15/1440,bw) else 2),q) for q in G] for x,y,e in zip(g[0],g[1],g[2])}
    k0=[(gi,int(np.floor(x/bw))) for gi,g in [(0 if q[3]<np.hypot(3.7/1440,bw) else (1 if q[3]<np.hypot(15/1440,bw) else 2),q) for q in C.g] for x in g[0]]
    p0=pb.copy(); p0[5]=0; m0=C.model(p0,R.PL,1.); NV=[]
    for of in offs:
        Oq,_,nq,_=Q.prep(L,r,off=of,plant=mod(p0,R.PL,1.),ttv=ttv,T14=T)
        if nq<max(1,.6*n): continue
        K=key(Q.fold(Oq,T)); v=np.array([(K[k][0]-m)/K[k][1] if k in K else np.nan for k,m in zip(k0,m0)]); 
        if np.isnan(v).mean()>.25: continue
        v[np.isnan(v)]=rng.normal(size=np.isnan(v).sum()); NV.append(v); quiet.append(of)
    # reference: ring fits to the bare model itself, for the directions of the ring signal
    pc=F.Prior((p0[3],p0[4]),None if lr is None else p0[2],slr); Xr,_,DD=F.grid(C,p0,pc,R.SATURN,y=m0,keep=True); nd=len(C.y); QG={}
    for i,j,J,res in DD: q,_=np.linalg.qr(J); QG[i,j]=(q,res-q@(q.T@res))
    Z=[]
    for v in NV:
        vv=np.r_[v,np.zeros(6)]
        for (i,j),(q,m) in QG.items():
            a=np.linalg.norm(m); 
            if a>.3: Z.append((F.WG[i,j],((vv-q@(q.T@vv))@m/a)**2,i,j))
    nq=len(NV); zz=np.average([z[1] for z in Z],weights=[z[0] for z in Z]) if Z else np.nan; beta=np.sqrt((4*1.2**2+(nq*zz if nq and zz==zz else 0))/(4+(nq if zz==zz else 0)))
    # Amendment 1: time averaging of the quiet stretches at the length of the shoulders (T14/8)
    m_=max(2,int(round(T/8/bw))); sq=[]
    for v in NV:
        i0=0
        for gi in sorted({k[0] for k in k0}):
            ng=sum(k[0]==gi for k in k0); w=v[i0:i0+ng]; i0+=ng; h=len(w)//m_
            if h>3: sq+=list((w[:h*m_].reshape(h,m_).mean(1)*np.sqrt(m_)))
    bav=float(np.sqrt((4*1.2**2+np.sum(np.minimum(np.square(sq),25.)))/(4+len(sq)))) if len(sq)>8 else np.nan
    cr=F.bare(C,pb,pr); red=cr[1]/nd; bq_=beta; beta=float(np.nanmax([1.,beta,bav,np.sqrt(red)]))
    for i,g in enumerate(C.g): C.g[i]=(g[0],g[1],g[2]*beta,g[3])
    C.e=C.e*beta; b,X,PG=F.pair(C,pb,pr,R.SATURN); d=X-b[1]; out=dict(id=r.id,kind=r.kind,n=n,sn=s['sn']/beta,beta=beta,zz=zz,nq=nq,red=red,p=b[0],chi0=b[1],d=d,lnB=lB(d),PG=PG,lr=np.nan if lr is None else lr,slr=slr,quiet=np.array(quiet),nd=nd,T=T,bav=bav,bqz=bq_)
    ref=Xr/beta**2; out['ref']=ref      # expected chi2 loss of each orientation if there is no ring (noise free)
    # quiet stretches through the same comparison (linear)
    J0=F.fit(C,R.PL,1.,p0,pc,1,m0)[2]; q0,_=np.linalg.qr(J0); QB={}
    nul=[]
    for v in NV:
        vv=np.r_[v/beta,np.where(pc.s<100,rng.normal(size=6),0)]; a0=vv-q0@(q0.T@vv); D=np.empty(X.shape)
        for (i,j),(q,m) in QG.items(): a=vv-q@(q.T@vv)+m/beta; D[i,j]=a@a-a0@a0
        nul.append(D)
    out['null']=np.array(nul); out['lnBnull']=np.array([lB(x) for x in nul])
    # planted ring in a quiet stretch, full fit
    gi=rng.choice(F.WG.size,p=F.WG.ravel()); i,j=np.unravel_index(gi,F.WG.shape); q=np.clip(F.QS[i]+rng.uniform(-.05,.05),.01,1); dl=F.DS[j]+rng.uniform(-1,1)*np.radians(7.5); out['inj_g']=(i,j,q,dl); out['lnBinj']=np.nan
    if quiet:
        N=R.nodes(R.SATURN,q,dl); sc=np.sqrt(R.area(N)); Oq,_,nn,_=Q.prep(L,r,off=quiet[rng.integers(len(quiet))],plant=mod(p0,N,sc),ttv=ttv,T14=T); Cq=F.Curve(Q.fold(Oq,T),P,T,W); 
        for a,g in enumerate(Cq.g): Cq.g[a]=(g[0],g[1],g[2]*beta,g[3])
        Cq.e=Cq.e*beta; pq=F.Prior(np.array([p0[3],p0[4]])+.05*rng.normal(size=2),None if lr is None else p0[2]+slr*rng.normal(),slr); bq,Xq,_=F.pair(Cq,p0,pq,R.SATURN); out['dinj']=Xq-bq[1]; out['lnBinj']=lB(out['dinj'])
    if n>1:      # both halves of the transits at the best orientation
        i,j=np.unravel_index(np.argmin(d),d.shape); N,sc=F.geo(R.SATURN,F.QS[i],F.DS[j]); h=[]
        for hf in (0,1):
            Ch=F.Curve(Q.fold(O,T,hf),P,T,W); Ch.e=Ch.e*beta; h.append(F.fit(Ch,N,sc,PG[i,j],pr,9)[1]-F.bare(Ch,b[0],pr)[1])
        out['half']=np.array(h)
    ds=[]
    for ro in SIZES: ds.append(F.grid(C,b[0],pr,R.opaque(ro),QS=Q6,DS=D6)[0]-b[1])
    out['dsize']=np.array(ds); np.savez_compressed(f'{OUT}/{r.id}.npz',**out); return out
if __name__=='__main__':
    for a,r in enumerate(S.itertuples()):
        if (want and r.id not in want and r.kind not in want) or a%npart!=part or os.path.exists(f'{OUT}/{r.id}.npz') or not os.path.exists(D1+f'/{r.id}.json'): continue
        t0=time.time()
        try: o=run(r)
        except Exception as x: print('ERR',r.id,repr(x)[:150],flush=True); continue
        if o: print(r.id,r.kind,'n%d'%o['n'],'S/N %.0f'%o['sn'],'beta %.2f (av %.2f dir %.2f red %.2f)'%(o['beta'],o['bav'],o['bqz'],o['red']**.5),'quiet %d'%o['nq'],'lnB %.2f'%o['lnB'],'null',np.round(o['lnBnull'],1).tolist(),'planted q%.2f lnB %.1f'%(o['inj_g'][2],o['lnBinj']),'best dchi2 %.1f'%o['d'].min(),'%.0fs'%(time.time()-t0),flush=True)
    print('RESULT stage2 part',part,'done',flush=True)
