"""End-to-end worlds on the real dates: old curve made -> selected to look as regular as the observed one -> published-style sine -> forecast -> later data scored. usage: ref4_sim.py ROUNDS"""
import sys,json,os,time,numpy as np; sys.path.insert(0,'check2'); import ref2_core as r
OUT='check2/out/sim.json'; R=json.load(open(OUT)) if os.path.exists(OUT) else {}
SC=['steady','half','am','saw','drift','coh3','red','low','drw','steep','halfcoh','halflow']
def r2(t,Y,k,Pmax,npf=36):
    H=r.H0(k); q0,_=np.linalg.qr(H); Y=Y-q0@(q0.T@Y); R0=(Y**2).sum(0); fs=np.linspace(1/Pmax,1/600.,npf); best=np.zeros(Y.shape[1]); ib=np.zeros(Y.shape[1],int)
    for i,f in enumerate(fs):
        a=2*np.pi*f*(t-r.T0); q,_=np.linalg.qr(np.c_[H,np.cos(a),np.sin(a)]); g=((q[:,H.shape[1]:].T@Y)**2).sum(0)/R0; m=g>best; best[m]=g[m]; ib[m]=i
    return best,1/fs[ib]
def fine(t,y,k,P0):
    b=None
    for P in 1/((1/P0)+np.linspace(-.12,.12,49)/P0):
        a=2*np.pi*(t-r.T0)/P; H=np.c_[r.H0(k),-np.cos(a),-np.sin(a)]; p=np.linalg.lstsq(H,y,rcond=None)[0]; c=((y-H@p)**2).sum()
        if b is None or c<b[0]: b=(c,P,p[-2:])
    return b[1],b[2]
D={}
bl=json.load(open('check2/out/blind_res.json'))
for x in bl:
    if x['tid'][0]!='G': continue
    n=x['n']; o=r.old(n); d=r.new(x['tid']); T=np.r_[o[0],d[0]]; Pmax=np.ptp(o[0])/1.5; ro,_=r2(o[0],o[1][:,None],o[3],max(Pmax,float(r.EPH[n]['P'])*1.02)); D[n]=dict(o=o,d=d,no=x['noise_old'],nn=x['noise_new'],r2=float(ro[0]),Pmax=max(Pmax,float(r.EPH[n]['P'])*1.02),P=float(r.EPH[n]['P']),A=float(r.EPH[n]['A']),z=r.ZZ[n])
print('objects',len(D),'observed old-curve R2 median %.2f, cycles in the old curve: median %.2f, 16-84 %.2f %.2f'%(np.median([v['r2'] for v in D.values()]),*np.percentile([np.ptp(v['o'][0])/v['P'] for v in D.values()],[50,16,84])),flush=True)
for rd in range(int(sys.argv[1])):
    for sc in SC:
        key=f'{sc}_{rd}'
        if key in R: continue
        rng=np.random.default_rng([4242,rd,SC.index(sc)]); t0=time.time(); rows=[]
        for n,v in D.items():
            to,_,eo,ko=v['o']; tn,_,en,kn=v['d']; T=np.r_[to,tn]; no=len(to); s,ta=v['nn'][:2]; s=np.clip(s,.03,.3)*dict(red=1.5,low=.6,halflow=.6).get(sc,1.); ta=np.clip(ta,50,3000); dt=abs(T[:,None]-T[None]); flick=sc in('drw','steep'); M=800 if flick else 60
            if sc=='steep': q=np.sqrt(3)*dt/(1.0*ta); K=s*s*(1+q)*np.exp(-q)
            else: K=s*s*np.exp(-dt/ta)
            L=np.linalg.cholesky(K+1e-7*np.eye(len(T))); z=rng.standard_normal((len(T),M)); wo=np.array(v['no'][2:])[np.searchsorted(np.unique(ko),ko)]; wn=np.array(v['nn'][2:])[np.searchsorted(np.unique(kn),kn)]
            P=v['P']; A=v['A']*(.5 if sc in('half','halfcoh','halflow') else 1.); ph=rng.uniform(0,2*np.pi); x=2*np.pi*(T-r.T0)/P+ph; sg=np.zeros(len(T)); so=np.argsort(T); mid=(to.min()+to.max())/2
            if sc=='drift': x=x+rng.choice([-1,1])*2*np.pi*.25*((T-mid)/(59900-mid))**2
            if sc in('coh3','halfcoh'): g=np.zeros(len(T)); dT=np.diff(T[so],prepend=T[so][0]); g[so]=np.cumsum(np.sqrt(2*dT/(3*P))*rng.standard_normal(len(T))); x=x+g
            if sc=='am': g=np.linalg.cholesky(.25*np.exp(-dt/1500.)+1e-8*np.eye(len(T)))@rng.standard_normal(len(T)); A=A*np.exp(g)
            if not flick: sg=-A*np.cos(x) if sc!='saw' else -A*sum(np.cos(k*x-(k-1)*np.pi/2)/k for k in range(1,6))
            Yo=L[:no,:no]@z[:no]+sg[:no,None]+np.hypot(wo,eo)[:,None]*rng.standard_normal((no,M)); q,Pb=r2(to,Yo,ko,v['Pmax']); j=int(np.argmin(abs(q-v['r2']))); yo=Yo[:,j]; yn=L[no:]@z[:,j]+sg[no:]+np.hypot(wn,en)*rng.standard_normal(len(tn))
            Pp,ab=fine(to,yo,ko,Pb[j]); Tm=(to.max()-to.min()); fs=r.freqs(Pp,Tm); out,cell=r.score(r.suff(to,yo,eo,ko,v['no'][2:],fs),r.suff(tn,yn,en,kn,v['nn'][2:],fs),fs,v['z']); lb,m,wj=out[0]; sl=r.slope((tn,yn,en,kn),v['nn'][2:],fs,m,cell)
            pe=[]
            for tt in (mid,57800.,59900.,60900.): a=2*np.pi*(tt-r.T0)/Pp-np.arctan2(ab[1],ab[0]); i=int(np.argmin(abs(T-tt))); xt=x[i]+2*np.pi*(tt-T[i])/P; pe.append(float(((a-xt)/(2*np.pi)+.5)%1-.5))
            rows.append([n,float(lb),*map(float,sl),pe,float(np.hypot(*ab)/v['A']),float(q[j]),float(Tm/Pp)])
        a=np.array([x[1:6] for x in rows]); pe=np.array([x[6] for x in rows]); mx=r.mix(a[:,0]); R[key]=dict(slope=float(r.combine(a[:,1],a[:,2])),quad=float(r.combine(a[:,3],a[:,4])),mix=[float(mx[0]),float(mx[1])],g10=int((a[:,0]>np.log(10)).sum()),g20=int((a[:,0]>np.log(20)).sum()),l3=int((a[:,0]<-3).sum()),slb=float(a[:,0].sum()),n=len(a),pe=[float(1.4826*np.median(abs(pe[:,i]))) for i in range(4)],mc=[float(np.cos(2*np.pi*pe[:,i]).mean()) for i in range(4)],q25=[float((abs(pe[:,i])>.25).mean()) for i in range(4)],Ar=float(np.median([x[7] for x in rows])),r2=float(np.median([x[8] for x in rows])),cyc=[float(z) for z in np.percentile([x[9] for x in rows],[16,50,84])])
        json.dump(R,open(OUT,'w'),indent=0); q=R[key]; print(key,'n',q['n'],'slope %.2f mix %.2f/%.2f >10: %d >20: %d <-3: %d'%(q['slope'],*q['mix'],q['g10'],q['g20'],q['l3']),'phase err',[round(z,3) for z in q['pe']],'mean cos',[round(z,2) for z in q['mc']],'R2 %.2f A %.2f cyc %.2f'%(q['r2'],q['Ar'],q['cyc'][1]),'%.0f s'%(time.time()-t0),flush=True)
print('RESULT keys',len(R))
