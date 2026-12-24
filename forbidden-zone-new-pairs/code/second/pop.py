# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# Second program, own reading. Full joint likelihood (m1,m2,z) with official injections; models = released fits of the claim's authors to the 153 OLD events, never refitted; new events scored.
import sys,os,json,h5py,numpy as np
GR=np.linspace(np.log(3.),np.log(400.),5001); MG=np.exp(GR); DG=GR[1]-GR[0]
def ix(m): p=np.clip((np.log(m)-GR[0])/DG,0,len(GR)-1.001); i=p.astype(np.int32); return i,(p-i).astype(np.float32)
def lk(T,I): i,r=I; return T[i]*(1-r)+T[i+1]*r
def planck(m,ml,d):
    x=m-ml; o=np.where(x<=0,0.,1.); k=(x>0)&(x<d); a=np.clip(d/x[k]+d/(x[k]-d),-500,500); o[k]=1/(1+np.exp(a)); return o
def norm(m,mu,s,lo):
    from math import erfc
    e=.5*erfc((lo-mu)/s/1.41421356); f=np.exp(-.5*((m-mu)/s)**2)/s/2.5066283*(m>=lo); return f/e if e>1e-30 else np.where(m>=lo,np.exp(-(np.minimum(m,1e3)-lo)*(lo-mu)/s**2)*(lo-mu)/s**2,0.)
def pl(m,a,lo,hi): b=1-a; n=(hi**b-lo**b)/b if abs(b)>1e-6 else np.log(hi/lo); return m**-a/n*((m>=lo)&(m<=hi))
def bpl(m,a1,a2,mb,lo,hi):
    f=np.where(m<mb,(m/mb)**-a1,(m/mb)**-a2)*((m>=lo)&(m<=hi)); g=lambda a,l,h:mb**a*((h**(1-a)-l**(1-a))/(1-a) if abs(1-a)>1e-6 else np.log(h/l)); return f/(g(a1,lo,mb)+g(a2,mb,hi)) if lo<mb<hi else f/np.trapezoid(f,m)
def laws(kind,d,k):
    """returns tables: f1(m1) , f2(m2) , gap(lo,hi) or None, pairing?"""
    v=lambda n:float(d[n][k])
    if kind=='pair':
        def one(t):
            lo=v('mmin_'+t); f=v(f'lam_{t}_0')*bpl(MG,v('alpha1_'+t),v('alpha2_'+t),v('mb_'+t),lo,v('mmax_'+t))+v(f'lam_{t}_1')*norm(MG,v('mu1_'+t),v('sigma1_'+t),lo)+(1-v(f'lam_{t}_0')-v(f'lam_{t}_1'))*norm(MG,v('mu2_'+t),v('sigma2_'+t),lo); return f*planck(MG,lo,v('delta_'+t))*(MG<=v('mmax_'+t))
        b=v('beta'); return one('m1')*MG**-b,one('m2')*MG**b,None,True
    lo=v('mlow_1'); c=pl(MG,v('alpha'),lo,300.) if 'alpha' in d else bpl(MG,v('alpha_1'),v('alpha_2'),v('break_mass'),lo,300.)
    f1=(v('lam_0')*c+v('lam_1')*norm(MG,v('mpp_1'),v('sigpp_1'),lo)+(1-v('lam_0')-v('lam_1'))*norm(MG,v('mpp_2'),v('sigpp_2'),lo))*planck(MG,lo,v('delta_m_1')); f1/=np.trapezoid(f1*MG,dx=DG)
    f2=MG**v('beta')*planck(MG,v('mlow_2'),v('delta_m_2')); gap=None
    if 'eta_low' in d: f2=f2*(1-v('A')/((1+(v('gap_low')/MG)**v('eta_low'))*(1+(MG/(v('gap_low')+v('gap_width')))**v('eta_high'))))
    elif 'gap_low' in d: gap=(v('gap_low'),v('gap_low')+v('gap_width'))
    if 'm2max' in d or 'mmax_2' in d: gap=(v('m2max' if 'm2max' in d else 'mmax_2'),1e4)
    if 'fall_m' in d: f2=f2/(1+(MG/v('fall_m'))**v('fall_s'))
    return f1,f2,gap,False
def cumt(y): c=np.zeros_like(y); c[...,1:]=np.cumsum((y[...,1:]+y[...,:-1])/2,-1)*DG; return c
def at(C,m): return np.interp(np.log(m),GR,C)
def normtab(f2,gap):   # integral of f2 dm2 up to m1, gap taken out
    C=cumt(f2*MG)
    if gap is None: return C
    a,b=at(C,gap[0]),at(C,gap[1]); return np.where(MG<gap[0],C,np.where(MG<gap[1],a,C-b+a))
ZZ=np.linspace(0,4,4001); _E=np.sqrt(.3065*(1+ZZ)**3+.6935); _d=np.concatenate([[0],np.cumsum((1/_E[1:]+1/_E[:-1])/2*(ZZ[1]-ZZ[0]))]); DV=_d**2/_E
class Inj:
    def __init__(s,t0,t1,cut=None,spin=False,m2min=3.):
        a=np.load(W_+'inj.npz'); x=a['x']; c={k:x[:,i] for i,k in enumerate(a['cols'])}; F=np.stack([c[k] for k in a['cols'] if k.endswith('far')]); F=np.where(F>=0,F,np.inf).min(0)
        k=(F<=1)&(c['time_geocenter']>=t0)&(c['time_geocenter']<t1)&(c['mass2_source']>m2min)&(c['mass1_source']<399); s.m1,s.m2,s.z=c['mass1_source'][k],c['mass2_source'][k],c['z'][k]
        s.w=c['weights'][k]*np.interp(s.z,ZZ,DV)*np.exp(-(c['lnpdraw_mass1_source']+c['lnpdraw_mass2_source_GIVEN_mass1_source']+c['lnpdraw_z'])[k])
        if spin: ch=c['chi_eff'][k]; lp=(c['lnpdraw_spin1_magnitude']+c['lnpdraw_spin2_magnitude'])[k]; h,e=np.histogram(ch,np.linspace(-1,1,41),weights=None,density=True); q=h[np.clip(((ch+1)/.05).astype(int),0,39)]; s.w=s.w*np.exp(-.5*((ch-.04)/spin)**2)/np.maximum(q,.02)
        if cut:
            from math import erf; s.w=s.w*np.array([.5*(1+erf(np.log(m/cut)/.12/1.4142)) for m in s.m1])
        s.i1,s.i2=ix(s.m1),ix(s.m2); s.lz=np.log1p(s.z); s.n=int(k.sum())
class Dat:
    def __init__(s,L):   # L = list of (m1,m2,z)
        s.st=np.cumsum([0]+[len(x[0]) for x in L[:-1]]); s.N=np.array([len(x[0]) for x in L]); s.m1=np.concatenate([x[0] for x in L]); s.m2=np.concatenate([x[1] for x in L]); s.z=np.concatenate([x[2] for x in L]); s.xw=np.concatenate([x[3] if len(x)>3 else np.ones(len(x[0])) for x in L]); s.i1,s.i2=ix(s.m1),ix(s.m2); s.lz=np.log1p(s.z); s.ok=(s.m2>3)&(s.m2<=s.m1)&(s.m1<399)
def dens(S,f1,f2,gap,pair,NT):
    p=lk(f1,S.i1)*lk(f2,S.i2)
    if not pair: p=p/np.maximum(lk(NT,S.i1),1e-30)
    if gap: p=p*((S.m2<gap[0])|(S.m2>gap[1]))
    return p
def score(kind,d,K,D,I,floor=0.):
    """joint ln L for each draw, also per event ln Z"""
    out=np.zeros(len(K)); ev=np.zeros((len(K),len(D.N)),np.float32); vr=np.zeros(len(K))
    for n,k in enumerate(K):
        f1,f2,gap,pair=laws(kind,d,k); NT=None if pair else normtab(f2,gap); la=float(d['lamb'][k]); a=(dens(I,f1,f2,gap,pair,NT)*I.w*np.exp((la-1)*I.lz)).sum(); p=dens(D,f1,f2,gap,pair,NT)*np.exp((la-2)*D.lz)*D.xw*D.ok; Z=np.add.reduceat(p,D.st)/D.N; Z=Z+floor*np.maximum(Z,p.max()*0)+0
        neff=Z**2*D.N**2/np.maximum(np.add.reduceat(p*p,D.st),1e-300); vr[n]=(1/np.maximum(neff,1e-9)).sum(); ev[n]=np.log(np.maximum(Z,1e-300)/a); out[n]=ev[n].sum()
    return out,ev,vr
# smooth sensitivity on a grid for the conditional score (own fit: quadratic in ln Mc and q, by weighted least squares on counts)
class Cond:
    def __init__(s,I,la=3.1,power=None):
        s.g1=np.linspace(np.log(20.),np.log(300.),70); s.sub=slice(0,5001,8); s.lm2=GR[s.sub]; M1,M2=np.exp(s.g1)[:,None],np.exp(s.lm2)[None,:]
        w=I.w*np.exp((la-1)*I.lz); x=np.log((I.m1*I.m2)**.6/(I.m1+I.m2)**.2); y=I.m2/I.m1; ex=np.linspace(np.log(12),np.log(150),13); ey=np.linspace(.1,1,8); A,_,_=np.histogram2d(x,y,[ex,ey],weights=w); B,_,_=np.histogram2d(x,y,[ex,ey],weights=w*w); n,_,_=np.histogram2d(x,y,[ex,ey]); X,Y=np.meshgrid((ex[1:]+ex[:-1])/2,(ey[1:]+ey[:-1])/2,indexing='ij'); g=n>=10
        dn=A[g]/(np.exp(2*X[g])*Y[g]**-1.2*(1+Y[g])**.4); sd=np.maximum(np.sqrt(B[g])/A[g],.03)   # dm1 dm2 = Mc^2/q^1.2*(1+q)^.4... dlnMc dq
        fe=lambda X,Y:np.stack([np.ones_like(X),X,X*X,X**3,Y,Y*Y,X*Y],-1); co=np.linalg.lstsq(fe(X[g],Y[g])/sd[:,None],np.log(dn)/sd,rcond=None)[0]; s.rms=float(np.std((np.log(dn)-fe(X[g],Y[g])@co)/sd))
        xm=np.log((M1*M2)**.6/(M1+M2)**.2); q=np.clip(M2/M1,.05,1); s.V=np.exp(fe(np.clip(xm,ex[0],ex[-1]),q)@co-20) if power is None else np.exp(power*xm); s.V=s.V*(M2<=M1*1.0001); s.V/=s.V.max()
    def nt(s,f2,gap):   # integral of f2 V dm2 for each m1 on g1
        y=f2[s.sub]*np.exp(s.lm2); 
        if gap: y=y*((np.exp(s.lm2)<gap[0])|(np.exp(s.lm2)>gap[1]))
        return (s.V*y).sum(1)
def scoreC(kind,d,K,D,C,h):
    lz=np.log(np.clip(D.m1,20.1,299)); p=(lz-C.g1[0])/(C.g1[1]-C.g1[0]); i=p.astype(int); r=p-i; ev=np.zeros((len(K),len(D.N)),np.float32); hw=np.interp(lz,C.g1,h)*np.exp(1.1*D.lz)*D.xw*D.ok
    for n,k in enumerate(K):
        f1,f2,gap,pair=laws(kind,d,k); T=np.maximum(C.nt(f2,gap),1e-30); p=lk(f2,D.i2)*hw/(T[i]*(1-r)+T[i+1]*r)
        if gap: p=p*((D.m2<gap[0])|(D.m2>gap[1]))
        ev[n]=np.log(np.maximum(np.add.reduceat(p,D.st)/D.N,1e-300))
    return ev.sum(1),ev
def lme(L): return float(L.max()+np.log(np.mean(np.exp(L-L.max()))))
def ess(L): p=np.exp(L-L.max()); return float(p.sum()**2/(p*p).sum())
FIT={'cutoff_no231123':('one','powerlaw1peak2_m2max_no231123'),'nogap_spin':('one','transition_spin_powerlaw1peak2_nogap'),'gap_spin':('one','transition_spin_powerlaw1peak2_m2gap_fixed_identical'),'nogap':('one','powerlaw1peak2_nogap'),'gap':('one','powerlaw1peak2_m2gap'),'LVK_broken':('one','powerlaw2peak2_nogap'),'LVK_broken_gap':('one','powerlaw2peak2_m2gap'),'notch':('one','powerlaw1peak2_m2notch'),'pairing':('pair','powerlaw2peak2_q_no231123')}; FIT={k:(a,W_+f'fits/{b}_result.hdf5') for k,(a,b) in FIT.items()}
def load(n,ND,seed=7):
    kind,f=FIT[n]; p=h5py.File(f,'r')['posterior']; d={k:np.asarray(p[k],float) for k in p if np.asarray(p[k][:1]).dtype.kind=='f'}; K=np.random.default_rng(seed).permutation(len(d['beta']))[:ND]; return kind,{k:v[K] for k,v in d.items()}
OLDC=('GWTC-2.1-confident','GWTC-3-confident','GWTC-4.0'); NEWC=('GWTC-5.0','GWTC-6.0')
def events(cats,far=1.):
    V={}
    for e in json.load(open(D_+'events.json')):
        if e['catalog'] in cats and (e['name'] not in V or e['version']>V[e['name']]['version']): V[e['name']]=e
    o=[]
    for n,e in sorted(V.items()):
        p={q['name']:q for q in e['default_parameters']}; b=lambda k:p[k]['best'] if k in p else None
        if b('far') is not None and b('far')<=far and b('mass_1_source') and b('mass_2_source')>3: o.append((n,p,e['catalog']))
    return o
def samples(n,p,rng,nmax=2000):
    for f in (W_+f'pe/{n}.npz',W_+f'pe_old/{n}.npz',W_+f'pe_newlow/{n}.npz'):
        if os.path.exists(f):
            a=np.load(f); g=(lambda k:a[k].astype(float)); m1,m2,z,c=(g('m1'),g('m2'),g('z'),g('chi')) if 'm1' in a else (g('mass_1_source'),g('mass_2_source'),g('redshift'),g('chi_eff')); s=rng.permutation(len(m1))[:nmax]; return np.maximum(m1,m2)[s],np.minimum(m1,m2)[s],z[s],c[s],'PE'
    s=lambda k:max(1e-3,(abs(p[k]['lower_error'])+abs(p[k]['upper_error']))/3.29); m=lambda k:p[k]['best']; a=rng.normal(size=(2,1000)); s1,s2,sM=s('mass_1_source'),s('mass_2_source'),s('total_mass_source') if 'total_mass_source' in p and p['total_mass_source']['lower_error'] else np.nan
    r=np.clip((sM**2-s1**2-s2**2)/2/s1/s2,-.95,.95) if np.isfinite(sM) else -.8; x=np.exp(np.log(m('mass_1_source'))+s1/m('mass_1_source')*a[0]); y=np.exp(np.log(m('mass_2_source'))+s2/m('mass_2_source')*(r*a[0]+np.sqrt(1-r*r)*a[1])); c=(p['chi_eff']['best'] or 0) if 'chi_eff' in p else 0.; z=p['redshift']['best'] or .2; return np.maximum(x,y),np.minimum(x,y),np.full(1000,z),np.full(1000,c),'TABLE'
