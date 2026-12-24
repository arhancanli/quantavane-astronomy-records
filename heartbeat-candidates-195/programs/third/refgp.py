"""third program's own test. Nothing imported from the first. Noise = white + slowly varying (Ornstein-Uhlenbeck) covariance per stretch of data, its size chosen by likelihood for every model and trial
alike; a constant and a slope per stretch are projected out. Tide = r^-3 [a - 3 b sin^2(nu+w)], a>0, 0<=b<=a, with the angle w of Gaia's orbit held fixed.
D = 2 x log-likelihood gain over 'velocity beaming only'. Nulls: other phases of the same period, wrong periods."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[k]='1'
import numpy as np, json
T0G=936.875   # J2017.5 in BTJD
def orb(e,n=2048):
    M=np.linspace(-np.pi,np.pi,n+1); E=M.copy()
    for _ in range(200): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))*.7
    return M/2/np.pi, 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)), 1-e*np.cos(E)
def read(fn,kind,P,nsec=6,seed=0):
    """segments [(t,y,sector)], y relative flux; kind 'c' or 's'; formats: per-sector arrays (second/lc) or p/s arrays (data/lc)"""
    z=np.load(fn,allow_pickle=False); X=[]
    if 'sec' in z.files:
        for s in np.unique(z['sec']): g=z['sec']==s; X.append((int(s),z['t'][g],z['p' if kind=='c' else 's'][g].astype(float)))
    else:
        for k in z.files:
            if k[0]=='t': X.append((int(k[1:]),z[k].astype(float),z[kind+k[1:]].astype(float)))
    X.sort(); 
    if len(X)>nsec: X=[X[i] for i in np.unique(np.round(np.linspace(0,len(X)-1,nsec)).astype(int))]
    S=[]; w=1/24 if P<4 else 2/24 if P<12 else 3/24
    for s,t,y in X:
        g=np.isfinite(t)&np.isfinite(y); t,y=t[g],y[g]
        if len(t)<100: continue
        y=y/np.median(y)-1; o=np.argsort(t); t,y=t[o],y[o]; cut=np.r_[0,np.nonzero(np.diff(t)>.5)[0]+1,len(t)]
        for a,b in zip(cut[:-1],cut[1:]):
            q=(t[a:b]>t[a]+.2)&(t[a:b]<t[b-1]-.1); tt,yy=t[a:b][q],y[a:b][q]
            if len(tt)<30 or tt[-1]-tt[0]<1.5: continue
            k=np.floor(tt/w); u,i=np.unique(k,return_index=True); i=np.r_[i,len(tt)]; tb=np.array([tt[p:q_].mean() for p,q_ in zip(i[:-1],i[1:])]); yb=np.array([np.median(yy[p:q_]) for p,q_ in zip(i[:-1],i[1:])])
            m=np.array([np.median(yb[max(0,j-4):j+5]) for j in range(len(yb))]); r=yb-m; sg=1.4826*np.median(np.abs(r))+1e-7; ok=np.abs(r)<7*sg if len(yb)>20 else np.ones(len(yb),bool)
            if ok.sum()>15: S.append((tb[ok],yb[ok],s))
    return S
class GP:
    def __init__(s,S,mask=None):
        s.S=S if mask is None else [(t[mask(t)],y[mask(t)],x) for t,y,x in S if mask(t).sum()>15]; s.t=np.concatenate([a[0] for a in s.S]); s.y=np.concatenate([a[1] for a in s.S]); s.sec=np.concatenate([np.full(len(a[0]),a[2]) for a in s.S])
        s.M=[]; s.ld=[]; s.lab=[]; s.id=np.cumsum([0]+[len(a[0]) for a in s.S]); W=[]
        for t,y,_ in s.S:
            d=np.diff(y); W.append(max(1.4826*np.median(np.abs(d-np.median(d)))/1.414,1e-5))
        A=np.array([y.std() for _,y,_ in s.S]); s.W=W
        for tau in (.8,4.):
            for f in (.12,.35,1.):
                Ms=[]; ld=0.
                for (t,y,_),w,a in zip(s.S,W,A):
                    C=(f*max(a,w))**2*np.exp(-np.abs(t[:,None]-t[None])/tau); C[np.diag_indices(len(t))]+=w*w; L=np.linalg.cholesky(C); Li=np.linalg.solve(L,np.eye(len(t))); x=np.c_[np.ones(len(t)),(t-t.mean())/(np.ptp(t)/2)]; q,r=np.linalg.qr(Li@x); Ms.append(Li-q@(q.T@Li)); ld+=2*np.log(np.diag(L)).sum()+2*np.log(np.abs(np.diag(r))).sum()
                s.M.append(Ms); s.ld.append(ld); s.lab.append((tau,f))
        s.wy=[np.concatenate([M@s.y[a:b] for M,a,b in zip(Ms,s.id[:-1],s.id[1:])]) for Ms in s.M]; s.yy=[w@w for w in s.wy]
    def ne(s,B):
        """normal equations per noise model for the columns B (n x k)"""
        out=[]
        for Ms,wy in zip(s.M,s.wy): b=np.concatenate([M@B[p:q] for M,p,q in zip(Ms,s.id[:-1],s.id[1:])]); out.append((b.T@b,b.T@wy))
        return out
def sol(G,g,idx):
    G=G[np.ix_(idx,idx)]; g=g[idx]; c=np.linalg.solve(G+1e-10*np.trace(G)*np.eye(len(idx)),g); return c@g,c
def cone(G,g):
    """columns: 0 free, 1 = a, 2 = b with a>0, 0<=b<=a. returns gain over column 0 alone is NOT subtracted"""
    d,c=sol(G,g,[0,1,2])
    if c[1]>0 and 0<=c[2]<=c[1]: return d,c
    best=(sol(G,g,[0])[0],np.array([sol(G,g,[0])[1][0],0,0]))
    d,c=sol(G,g,[0,1]); 
    if c[1]>0 and d>best[0]: best=(d,np.r_[c,0])
    K=np.array([[1,0],[0,1],[0,1]],float); G2=K.T@G@K; g2=K.T@g; d,c=sol(G2,g2,[0,1])
    if c[1]>0 and d>best[0]: best=(d,np.r_[c[0],c[1],c[1]])
    return best
class Star:
    def __init__(s,S,e,w,mask=None):
        s.gp=GP(S,mask); s.e=e; s.w=np.radians(w); s.ph,s.nu,s.r=orb(e); s.nu=np.unwrap(s.nu); s.fw=max(((s.r**-3-s.r[0]**-3)>.5*(s.r**-3-s.r[0]**-3).max()).mean(),.02)
    def x(s,P,T): return ((s.gp.t-T)/P+.5)%1-.5
    def cols(s,x,w=None):
        w=s.w if w is None else w; nu=np.interp(x,s.ph,s.nu); r=np.interp(x,s.ph,s.r); r3=r**-3; r2=r**-2; return dict(beam=np.cos(nu+w),a=r3,b=-3*r3*np.sin(nu+w)**2,c2=r3*np.cos(2*nu),s2=r3*np.sin(2*nu),h=r2,hs=r2*np.sin(nu+w))
    def L(s,q,yy,ld): return -.5*(yy-q)-.5*ld
    def tide(s,P,T,full=False,w=None):
        c=s.cols(s.x(P,T),w); N=s.gp.ne(np.c_[c['beam'],c['a'],c['b']]); l0=max(s.L(sol(G,g,[0])[0],yy,ld) for (G,g),yy,ld in zip(N,s.gp.yy,s.gp.ld)); R=[cone(G,g) for G,g in N]; l=[s.L(r[0],yy,ld) for r,yy,ld in zip(R,s.gp.yy,s.gp.ld)]; k=int(np.argmax(l)); D=2*(l[k]-l0); return (D,R[k][1],k) if full else D
    def free(s,P,T):
        c=s.cols(s.x(P,T)); N=s.gp.ne(np.c_[c['beam'],c['a'],c['c2'],c['s2']]); l0=max(s.L(sol(G,g,[0])[0],yy,ld) for (G,g),yy,ld in zip(N,s.gp.yy,s.gp.ld)); R=[sol(G,g,[0,1,2,3]) for G,g in N]; l=[s.L(r[0],yy,ld) for r,yy,ld in zip(R,s.gp.yy,s.gp.ld)]; k=int(np.argmax(l)); q=R[k][1]; S=q[1]+0; h=np.hypot(q[2],q[3]); wl=np.degrees(.5*np.arctan2(-q[3],q[2]))%180; return 2*(l[k]-l0),q,wl,(q[1]+h)
    def other(s,P,T,B,first=1):
        """gain of free columns B over beaming alone at P,T"""
        c=s.cols(s.x(P,T)); N=s.gp.ne(np.c_[c['beam'],B]); l0=max(s.L(sol(G,g,[0])[0],yy,ld) for (G,g),yy,ld in zip(N,s.gp.yy,s.gp.ld)); return 2*(max(s.L(sol(G,g,list(range(B.shape[1]+1)))[0],yy,ld) for (G,g),yy,ld in zip(N,s.gp.yy,s.gp.ld))-l0)
    def heat(s,P,T):
        """heat and light of a companion: a r^-2 (1 + k sin(nu+w)), a>0, |k|<=1 -> written as a cone: u=r2(1+sin), v=r2(1-sin), both coefficients >=0"""
        c=s.cols(s.x(P,T)); N=s.gp.ne(np.c_[c['beam'],c['h']+c['hs'],c['h']-c['hs']]); l0=max(s.L(sol(G,g,[0])[0],yy,ld) for (G,g),yy,ld in zip(N,s.gp.yy,s.gp.ld)); b=-1e99
        for (G,g),yy,ld in zip(N,s.gp.yy,s.gp.ld):
            for idx in ([0],[0,1],[0,2],[0,1,2]):
                d,q=sol(G,g,idx)
                if (q[1:]>=0).all() and (l:=s.L(d,yy,ld))>b: b=l; A=(idx,q)
        return 2*(b-l0),A
    def search(s,P,T,off,Ps): 
        R=[(s.tide(p,T+o),p,T+o) for p in Ps for o in off]; return max(R,key=lambda r:r[0])
def one(fn,P,sP,e,w,w_e,tp,stp,seed=0,kinds='cs',nn=20,nsec=6,extra=False):
    out={}; rng=np.random.default_rng(seed)
    for kind in kinds:
        S=read(fn,kind,P,nsec)
        if not S: out[kind]=None; continue
        s=Star(S,e,w); t=s.gp.t; tm=np.median(t); n=np.round((tm-T0G-tp)/P); T=T0G+tp+n*P; sg=np.hypot(stp,n*sP); st=s.fw*P/4; win=min(max(2.5*sg,1.01*st),.2*P); off=np.arange(0,win,st); off=np.r_[-off[:0:-1],off]; sp=min(3*sP,s.fw*P*.5/max(1,(np.ptp(t)/2/P))*6); nP=int(np.clip(1+2*np.ceil(sp*np.ptp(t)/2/P/st*1.),1,7)); Ps=P+np.linspace(-sp,sp,nP) if nP>1 else np.array([P])
        D,Pb,Tb=s.search(P,T,off,Ps)
        for q in (.5,.25,.12): D,Pb,Tb=max([(D,Pb,Tb)]+[(s.tide(Pb+i*q*st*P/max(np.ptp(t)/2,P),Tb+j*q*st),Pb+i*q*st*P/max(np.ptp(t)/2,P),Tb+j*q*st) for i,j in ((1,0),(-1,0),(0,1),(0,-1))],key=lambda r:r[0])
        hw=win/P+s.fw; ph=np.arange(0,1,s.fw/4); ph=ph[(ph>hw)&(ph<1-hw)]; Dp=np.array([s.tide(Pb,Tb+x*P) for x in ph]) if len(ph) else np.array([0.])
        Dn=[]
        while len(Dn)<nn:
            f=rng.uniform(.75,1.33)
            if abs(f-1)>.05: Dn.append(s.search(P*f,T+rng.uniform(0,1)*P,off*f,[P*f])[0])
        Df,q,wl,Sf=s.free(Pb,Tb); D,c,k=s.tide(Pb,Tb,True); dw=(wl-w+90)%180-90
        x=s.x(Pb,Tb); C=s.cols(x); mod=c[1]*C['a']+c[2]*C['b']; mg=np.linspace(-.5,.5,1025); Cg=dict(a=np.interp(mg,s.ph,s.r)**-3); nu=np.interp(mg,s.ph,s.nu); tm_=c[1]*Cg['a']-3*c[2]*Cg['a']*np.sin(nu+s.w)**2
        # does every sector show it: amplitude of the best shape, sector by sector
        Am=[]
        for z in np.unique(s.gp.sec):
            g=(s.gp.sec==z).astype(float); G,h=s.gp.ne(np.c_[C['beam']*g,mod*g])[k]
            if G[1,1]<1e-9: continue
            v=np.linalg.pinv(G); a=v@h; Am.append((int(z),round(float(a[1]),2),round(float(np.sqrt(v[1,1])),2)))
        npas=len(np.unique(np.round((t-Tb)/Pb)[np.abs(x)<max(s.fw,.02)]))
        o=dict(D=round(float(D),1),Dfree=round(float(Df),1),dw=round(float(dw),1),pmax=round(float(Dp.max()),1),p95=round(float(np.percentile(Dp,95)),1),nmax=round(float(max(Dn)),1),n50=round(float(np.median(Dn)),1),off=round(float((Tb-T)/P),4),win=round(float(win/P),4),fw=round(float(s.fw),3),P=float(Pb),T=float(Tb),pp=round(float(np.ptp(tm_)*1e6)),s2=round(float(c[2]/c[1]),3) if c[1]>0 else None,npas=int(npas),sec=Am,noise=s.gp.lab[k],n=len(t))
        if extra: o.update(extras(s,S,Pb,Tb,P,e,w,D,c,nn,rng,extra))
        out[kind]=o
    return out
def extras(s,S,P,T,PG,e,w,D,c,nn,rng,q):
    """fakes: heat alone, waves locked to the orbit, half and double period, spots at the pseudo-synchronous period, eclipses at the two conjunctions cut out"""
    o={}; C=s.cols(s.x(P,T)); Dh,A=s.heat(P,T); o['heat']=round(float(Dh),1); o['heat_free']=round(float(s.other(P,T,np.c_[C['h'],C['hs']])),1); x=s.x(P,T)*2*np.pi; W=np.c_[np.cos(x),np.sin(x),np.cos(2*x),np.sin(2*x)]; o['wave']=round(float(s.other(P,T,W)),1); o['wave_tide']=round(float(s.other(P,T,np.c_[W,C['a'],C['b']])),1); o['heat_tide']=round(float(s.other(P,T,np.c_[C['h'],C['hs'],C['a'],C['b']])),1); o['tide_u']=round(float(s.other(P,T,np.c_[C['a'],C['b']])),1)
    # ellipsoidal light of a circular orbit: cos 2(phi) + cos phi at P, free phase is 'wave'; same tide model at P/2 and 2P
    st=s.fw*P/4; f=lambda p: max(s.tide(p,T+z*p) for z in np.arange(0,1,s.fw/4)); o['half']=round(float(f(P/2)),1); o['double']=round(float(max(s.tide(2*P,T),s.tide(2*P,T+P))),1)
    fps=(1+7.5*e**2+5.625*e**4+.3125*e**6)/((1-e*e)**1.5*(1+3*e*e+.375*e**4)); Pp=P/fps; o['Pps']=round(Pp,4); b=0
    for f_ in np.linspace(.93,1.07,29): x=2*np.pi*(s.gp.t-T)/(Pp*f_); b=max(b,s.other(P,T,np.c_[np.cos(x),np.sin(x),np.cos(2*x),np.sin(2*x)]))
    o['spots_ps']=round(float(b),1)
    # conjunctions from Gaia's own angle: nu+w = 90 and 270 deg; half width = (R1+R2)/speed at that place, R2=R1 taken (upper limit)
    a=q['a_rsun']; nu=np.unwrap(s.nu); W_=[]; 
    for ang in (90.,270.):
        for k in (-720,-360,0,360,720):
            z=np.radians(ang+k)-s.w
            if nu[0]<=z<=nu[-1]: p0=float(np.interp(z,nu,s.ph)); r=float(np.interp(p0,s.ph,s.r)); v=2*np.pi*a*np.sqrt(1-e*e)/r/P; W_.append((p0,min(2*q['R1']/v/P*1.2,.12)))
    o['conj']=[(round(x,3),round(h,3)) for x,h in W_]; M=lambda t: np.all([np.abs(((t-T)/P-x+.5)%1-.5)>h for x,h in W_],0); keep=float(M(s.gp.t).mean()); o['cut_keep']=round(keep,3)
    try:
        s2=Star(S,e,w,M); D2,c2,_=s2.tide(P,T,True); ph=np.arange(0,1,s.fw/2); ph=ph[(ph>1.5*s.fw)&(ph<1-1.5*s.fw)]; o['cut_D']=round(float(D2),1); o['cut_pmax']=round(float(max([s2.tide(P,T+x*P) for x in ph] or [0])),1); o['cut_a']=round(float(c2[1]/c[1]),2) if c[1]>0 else None; o['cut_heat']=round(float(s2.heat(P,T)[0]),1)
    except Exception as x: o['cut_D']=None; o['cut_err']=repr(x)[:60]
    return o
