"""Second program for the planet limit (RULE2.md part B). Own code: nothing from ../code. Usage: python wd2_lim.py calib | blind | open | sens"""
import sys,os,json,hashlib,time; os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['VECLIB_MAXIMUM_THREADS']='1'
import numpy as np,pandas as pd; from scipy.optimize import minimize
B='../'; O=B+'check2/out/'; YR=365.25*86400; MJ=1/1047.57; MH=.62
def read(sub,ids):
    p=O+'transits_%s.npz'%sub
    if os.path.exists(p): z=np.load(p,allow_pickle=True)['S'].item(); return z
    S={}
    for s in ids:
        f=B+'data/%s/%s.npz'%(sub,s)
        if not os.path.exists(f): continue
        z=np.load(f,allow_pickle=True); o=[]
        for i,t in enumerate(z['transit_id'].astype(np.int64)):
            w,e,p_,u=[np.array([np.nan if q is None else float(q) for q in z[c][i]]) for c in('centroid_pos_al','centroid_pos_error_al','scan_pos_angle','used_by_agis_al')]; k=np.isfinite(w+e+p_)&(u>0)&(e>0); b=float(z['obs_time_bary_corr'][i])
            if k.sum()<3 or not np.isfinite(b): continue
            md=np.median(w[k]-0); wt=1/e[k]**2; T=((int(t)>>17)*204800*1.00000001+1.206873e17+b)/1e9/YR-(2457936.0-2455197.5)/365.25; pm=np.radians(p_[k]); pa=np.arctan2(np.sin(pm).mean(),np.cos(pm).mean()); o.append((T,pa,float(z['parallax_factor_al'][i]),(w[k]*wt).sum()/wt.sum(),wt.sum()**-.5,(int(t)>>15)&3))
        S[int(s)]=dict(d=np.array(sorted(o)).T,g=float(z['g_mag'][0]) if 'g_mag' in z else np.nan)
    np.savez(p,S=np.array(S,dtype=object)); return S
F=np.arange(1/3100.,1/245.,1/(6*2000.)); GR=np.array([(1/f/365.25,e,(j+.5*(n>1))/n) for f in F for e,n in((0.,1),(.3,6),(.6,10),(.8,14)) for j in range(n)])
def XY(t,P,e,ph):
    m=2*np.pi*np.mod(t/P-ph+.5,1)-np.pi; E=m+e*np.sin(m)/(1-np.sin(m+e)+np.sin(m)) if False else m+.85*e*np.sign(np.sin(m))
    for _ in range(9): s,c=np.sin(E),np.cos(E); f=E-e*s-m; g=1-e*c; E=E-f/(g-.5*f*e*s/g)
    return np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)
EV=(2015.421-2017.5,2016.642-2017.5,2018.921-2017.5)
def baseM(d,acc):
    t,p,f,w,e,fv=d; s,c=np.sin(p),np.cos(p); L=[s,c,f,t*s,t*c]; seg=np.digitize(t,EV); sg=np.where(fv==0,.5,-.5)
    for k in range(4):
        q=seg==k
        if q.sum()>=6 and min((sg[q]>0).sum(),(sg[q]<0).sum())>=2: L.append(np.where(q,sg,0))
    if acc: L+=[t*t*s,t*t*c]
    return np.array(L).T
class St:
    def __init__(s,d,k,grid=True):
        s.d=d; s.sg=d[4]*k; s.y=d[3]/s.sg; s.n=len(s.y); s.Q=[np.linalg.qr(baseM(d,a)/s.sg[:,None])[0] for a in(0,1)]; s.G=[None,None]; s.sc=(np.sin(d[1])/s.sg,np.cos(d[1])/s.sg)
    def grid(s,a):
        if s.G[a] is None:
            X=np.array([XY(s.d[0],*q) for q in GR]); A=np.stack([X[:,0]*s.sc[0],X[:,1]*s.sc[0],X[:,0]*s.sc[1],X[:,1]*s.sc[1]],2); A=A-np.einsum('ij,mjk->mik',s.Q[a]@s.Q[a].T,A); q,r=np.linalg.qr(A); dg=np.abs(np.diagonal(r,axis1=1,axis2=2)); q=q*(dg>1e-3*dg.max(1)[:,None])[:,None,:]; s.G[a]=q.transpose(0,2,1).reshape(len(GR)*4,-1).astype(np.float32)
        return s.G[a]
    def fit(s,a,q,r):
        P=np.exp(np.clip(q[0],np.log(200/365.25),np.log(3300/365.25))); e=.93/(1+np.exp(-q[1])); X,Y=XY(s.d[0],P,e,q[2]); A=np.array([X*s.sc[0],Y*s.sc[0],X*s.sc[1],Y*s.sc[1]]).T; A=A-s.Q[a]@(s.Q[a].T@A); H=A.T@A; H[np.diag_indices(4)]*=1+1e-8; b=A.T@r
        try: x=np.linalg.solve(H,b)
        except np.linalg.LinAlgError: return 0,P,e,np.zeros(4)
        return float(b@x),P,e,x
    def run(s,Y,plx,T,refine=True):
        """Y (m,n) whitened positions -> list of dicts"""
        Y=np.atleast_2d(Y); R=[Y-(Y@Q)@Q.T for Q in s.Q]; c=[(r*r).sum(1) for r in R]; use=(c[0]-c[1]>20).astype(int); g=np.zeros(len(Y)); P=g.copy(); ec=g.copy(); m=g.copy(); red=g.copy(); a0=g.copy()
        for a in(0,1):
            I=np.flatnonzero(use==a)
            if not len(I): continue
            G=s.grid(a); Z=(G@R[a][I].T.astype(np.float32)); Z=(Z*Z).reshape(len(GR),4,-1).sum(1); j=Z.argmax(0)
            for u,i in enumerate(I):
                p,e,ph=GR[j[u]]; g0=float(Z[j[u],u]); dof=s.n-s.Q[a].shape[1]-7; r0=max(1,(c[a][i]-g0)/dof); q=np.array([np.log(p),np.log(max(e,.05)/(.93-max(e,.05))),ph]); r=R[a][i]
                if refine and g0/r0>=.75*T: mm=minimize(lambda x:-s.fit(a,x,r)[0],q,method='Nelder-Mead',options=dict(maxiter=220,xatol=1e-4,fatol=.02,initial_simplex=[q,q+np.array([.05,0,0]),q+np.array([0,.7,0]),q+np.array([0,0,.05])])); q=mm.x
                v,p,e,x=s.fit(a,q,r)
                if v<g0 and refine: v,p,e,x=s.fit(a,np.array([np.log(GR[j[u]][0]),np.log(max(GR[j[u]][1],.02)/(.93-max(GR[j[u]][1],.02))),GR[j[u]][2]]),r)
                B_,G_,A_,F_=x; h=(x@x)/2; w=A_*G_-B_*F_; al=np.sqrt(h+np.sqrt(max(h*h-w*w,0))); rd=(c[a][i]-v)/dof; g[i],P[i],ec[i],red[i],a0[i]=v/max(1,rd),p*365.25,e,rd,al
                y=al/plx; M=y*(MH/p)**(2/3) if False else 0; mm_=.005
                for _ in range(40): mm_=y*((MH+mm_)/p)**(2/3) if True else 0
                m[i]=mm_/MJ
        return dict(gain=g,P=P,e=ec,m=m,red=red,a0=a0,acc=use)
def kf(tab): return lambda g:float(np.interp(g,tab[0],tab[1]))
def ctl(half):
    S=read('ctl',[f[:-4] for f in os.listdir(B+'data/ctl')]); K=[k for k in sorted(S) if len(S[k]['d'][0])>=30]; K=[k for k in K if (int(hashlib.sha256(str(k).encode()).hexdigest(),16)&1)==half]; o={}
    for k in K:
        d=S[k]['d']; x=np.linalg.lstsq(baseM(d,0)/d[4][:,None],d[3]/d[4],rcond=None)[0]
        if x[2]<2: o[k]=S[k]
    return o
def redc(d): A=baseM(d,0)/d[4][:,None]; y=d[3]/d[4]; Q=np.linalg.qr(A)[0]; r=y-Q@(Q.T@y); return r@r/(len(y)-A.shape[1])
def shuf(d,r,rng):
    v=np.split(np.arange(len(r)),np.flatnonzero(np.diff(d[0])>1/365.25)+1); o=np.concatenate([v[i] for i in rng.permutation(len(v))]); return r[o]*rng.choice([-1,1])
def wd():
    A=pd.read_csv(B+'data/sampleA.csv'); S=read('ea',[str(i) for i in A.GaiaEDR3]); px=dict(zip(A.GaiaEDR3,A.Plx)); return {i:S[i] for i in A.GaiaEDR3 if i in S and len(S[i]['d'][0])>=25},px
def planet(rng,d,plx):
    m=np.exp(rng.uniform(np.log(2),np.log(13))); P=np.exp(rng.uniform(0,np.log(6))); e=min(rng.beta(.867,3.03),.95); ci=rng.uniform(-1,1); w,Om,ph=rng.uniform(0,2*np.pi),rng.uniform(0,2*np.pi),rng.uniform(); mm=m*MJ; a0=plx*(P*P*(MH+mm))**(1/3)*mm/(MH+mm); X,Y=XY(d[0],P,e,ph); c,s,C,Z=np.cos(w),np.sin(w),np.cos(Om),np.sin(Om)
    return (m,P*365.25,e,a0),a0*((c*Z+s*C*ci)*X+(-s*Z+c*C*ci)*Y)*np.sin(d[1])+a0*((c*C-s*Z*ci)*X+(-s*C-c*Z*ci)*Y)*np.cos(d[1])
def isf(z,T,lo=1,hi=20,p0=250,p1=3000): return (z['gain']>=T)&(z['red']<1.6)&(z['m']>=lo)&(z['m']<=hi)&(z['P']>=p0)&(z['P']<=p1)
if __name__=='__main__':
    w=sys.argv[1]; t0=time.time(); rng=np.random.default_rng(int(hashlib.sha256(('wd2'+w).encode()).hexdigest()[:8],16))
    if w=='calib':
        H=[ctl(0),ctl(1)]; W_,px=wd(); print('white dwarfs %d, controls %d + %d, templates %d, %.0f s'%(len(W_),len(H[0]),len(H[1]),len(GR),time.time()-t0),flush=True); g=np.array([v['g'] for v in H[0].values()]); r=np.array([redc(v['d']) for v in H[0].values()]); b=np.quantile(g,np.linspace(0,1,7)); tab=[[],[]]
        for lo,hi in zip(b[:-1],b[1:]): q=(g>=lo)&(g<=hi); tab[0].append(float(np.median(g[q]))); tab[1].append(float(np.sqrt(np.percentile(r[q],41))))
        print('k(G)',np.round(tab,3).tolist()); gw=np.array([[v['g'],redc(v['d'])/kf(tab)(v['g'])**2] for v in W_.values()]); print('reduced chi2 of the white dwarfs with this k: 10, 25, 41, 50, 75 percent',np.round(np.percentile(gw[:,1],[10,25,41,50,75]),2)); N=[[],[]]; pl=np.array(list(px.values()))
        for h in(0,1):
            for k,v in H[h].items():
                s=St(v['d'],kf(tab)(v['g'])); r=s.y-s.Q[0]@(s.Q[0].T@s.y); r=r/np.sqrt(max(1,r@r/(s.n-s.Q[0].shape[1]))); z=s.run(np.array([shuf(v['d'],r,rng) for _ in range(25)]),30.,1e9,False); N[h]+=list(z['gain'])
            print('half',h,len(N[h]),'shuffled searches: median %.1f, 99%% %.1f, 1 in 1000 %.1f, 1 in 2000 %.1f'%(np.median(N[h]),*np.quantile(N[h],[.99,.999,.9995])),'%.0f s'%(time.time()-t0),flush=True)
        T=float(np.quantile(N[0],.9995)); print('T = %.1f; second half above T: %d of %d'%(T,(np.array(N[1])>T).sum(),len(N[1]))); C=[]
        for k,v in H[1].items(): s=St(v['d'],kf(tab)(v['g'])); near=[p for i,p in px.items() if i in W_ and abs(W_[i]['g']-v['g'])<.3] or [40.]; p=float(rng.choice(near)); z=s.run(s.y,p,T); C.append(dict(id=k,g=v['g'],plx=p,**{q:float(z[q][0]) for q in z},box=bool(isf(z,T,2,13,365.25,2191.5)[0]),wide=bool(isf(z,T)[0])))
        C=pd.DataFrame(C); C.to_csv(O+'lim_controls2.csv',index=False); print('second-half control stars at white-dwarf distances: in the box %d of %d, wide box %d'%(C.box.sum(),len(C),C.wide.sum())); json.dump(dict(T=T,k=tab),open(O+'lim_calib.json','w'))
    cal=json.load(open(O+'lim_calib.json')); T,k=cal['T'],kf(cal['k'])
    if w=='blind':
        W_,px=wd(); ids=list(W_); sec=os.urandom(16).hex(); ch=sorted(ids,key=lambda i:hashlib.sha256((sec+str(i)).encode()).hexdigest())[:40]; key=[]; R=[]
        for i in ch: par,x=planet(np.random.default_rng(int(hashlib.sha256((sec+'p'+str(i)).encode()).hexdigest()[:15],16)),W_[i]['d'],px[i]); W_[i]['d']=W_[i]['d'].copy(); W_[i]['d'][3]+=x; key.append((i,)+par)
        json.dump(dict(secret=sec,key=key),open(O+'blind_key.json','w'))
        for i,v in W_.items(): s=St(v['d'],k(v['g'])); z=s.run(s.y,px[i],T); R.append(dict(id=i,g=v['g'],plx=px[i],**{q:float(z[q][0]) for q in z},box=bool(isf(z,T,2,13,365.25,2191.5)[0]),wide=bool(isf(z,T)[0])))
        pd.DataFrame(R).to_csv(O+'blind_finds.csv',index=False); print('list of finds written, key not read. %.0f s'%(time.time()-t0))
    if w=='real':
        W_,px=wd(); R=[]
        for i,v in W_.items(): s=St(v['d'],k(v['g'])); z=s.run(s.y,px[i],T); R.append(dict(id=i,g=v['g'],plx=px[i],n=s.n,redbase=redc(v['d'])/k(v['g'])**2,**{q:float(z[q][0]) for q in z},box=bool(isf(z,T,2,13,365.25,2191.5)[0]),wide=bool(isf(z,T)[0])))
        pd.DataFrame(R).to_csv(O+'real.csv',index=False); print('real search written to out/real.csv, not printed. %.0f s'%(time.time()-t0))
    if w=='sens':
        W_,px=wd(); p=O+'lim_inject.csv'; done=set(pd.read_csv(p,usecols=['id']).id) if os.path.exists(p) else set(); M=int(sys.argv[2])
        for n,(i,v) in enumerate(W_.items()):
            if i in done: continue
            s=St(v['d'],k(v['g'])); q=[planet(rng,v['d'],px[i]) for _ in range(M)]; Y=s.y+np.array([x for _,x in q])/s.sg; z=s.run(Y,px[i],T); f=isf(z,T); d=pd.DataFrame([a for a,_ in q],columns='m P e a0'.split()); d.insert(0,'id',i); d['found']=f; d['gain'],d['mfit'],d['Pfit'],d['a0fit'],d['red']=z['gain'],z['m'],z['P'],z['a0'],z['red']; d.round(4).to_csv(p,mode='a',header=not os.path.exists(p),index=False)
            if n%50==0: print(n,'%.0f s'%(time.time()-t0),flush=True)
        print('RESULT sens done %.0f s'%(time.time()-t0))
