"""Program C, written apart from life_core.py: 120 real layers, no table, no analytic level, plain random prior draws.
life_second.py bayes  -> ln B of six molecules on the real spectra
life_second.py linear -> a search without any atmosphere model: weighted least squares with the logarithm of each cross section as template"""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys,csv,math,time; import numpy as np
R=ROOT
def spec(p,s): return np.array([[float(x) for x in r] for r in list(csv.reader(open(R+f'data/spec_{p}_{s}.csv')))[1:]])
CUT={'K2-18b':(5.7,11.9),'TOI-270d':(5.4,11.),'TOI-732c':(5.7,11.9)}
PAR={'K2-18b':(2.56,8.63,.44,('CH4','CO2')),'TOI-270d':(2.19,4.78,.38,('CH4','CO2','H2O')),'TOI-732c':(2.41,8.04,.38,('CH4','CO2','H2O'))}   # CO has no lines here; it only adds weight
MOL={'CH4':16.04,'CO2':44.01,'H2O':18.015}
GRID0,DG=820.,.002
def vapour(cas):
    x0=x1=n=None; ys=[]; tr=False; f=1.; on=False
    for l in open(R+f'data/nist/{cas}.jdx',encoding='latin-1'):
        if l.startswith('##'):
            on=l.startswith('##XYDATA'); k,v=l[2:].split('=',1); v=v.strip()
            if k=='FIRSTX': x0=float(v)
            if k=='LASTX': x1=float(v)
            if k=='YFACTOR': f=float(v)
            if k=='YUNITS': tr='TRANS' in v.upper()
            continue
        if on: ys+= [float(t)*f for t in l.replace('-',' -').split()[1:]]
    y=np.array(ys); x=np.linspace(x0,x1,len(y)); y=-np.log10(np.clip(y,1e-3,None)) if tr else y
    if x[0]>x[-1]: x,y=x[::-1],y[::-1]
    y=y-np.percentile(y[(x>830)&(x<2600)],3); return x,y/y[(x>820)&(x<2030)].max()
DMS=np.loadtxt(R+'data/tmpl_DMS.csv',delimiter=',')
def sigma(name,nu):
    if name=='DMS': return np.maximum(np.interp(nu,DMS[:,0],DMS[:,1]),3e-3*DMS[:,1].max())
    if name in MOL: return np.maximum(np.load(R+f'data/xs0.01_{name}.npy',mmap_mode='r')[np.round((nu-GRID0)/DG).astype(int)],1e-29).astype(float)
    x,y=vapour(name); return 3e-19*np.maximum(np.interp(nu,x,y),1e-3)
def cia(nu): return np.exp(np.interp(nu,[830,950,1100,1300,1550,1800,2030],np.log([4.5e-45,3e-45,2.2e-45,9e-46,2.2e-46,6e-47,2.5e-47])))
def bayes():
    kb,mu,G=1.380649e-23,1.66053907e-27,6.6743e-11; rng=np.random.default_rng(2024)
    for p,names in {'TOI-270d':[('115117',56.1,'isobutene 2.32 4.27'),('78795',68.1,'isoprene 1.34 2.04'),('624920',94.2,'DMDS 0.62 1.02')],'TOI-732c':[('110827',84.2,'cyclohexane 4.3 6.2'),('115117',56.1,'isobutene 2.3 4.8')]}.items():
        rp,mp,rs,base=PAR[p]; rp*=6.371e6; rs*=6.957e8; g=G*mp*5.972e24/rp**2; S=[spec(p,s) for s in('JExoRES','JexoPipe')]; S=[s[(s[:,0]>CUT[p][0])&(s[:,0]<CUT[p][1])] for s in S]; nb=len(S[0]); m=20
        nu=np.concatenate([np.sort(rng.uniform(1e4/(w+h),1e4/(w-h),m)) for w,h in S[0][:,:2]]); sb=np.array([sigma(b,nu) for b in base]); kc=cia(nu)
        P=np.logspace(-6,1,121); Pm=np.sqrt(P[1:]*P[:-1]); dlnp=math.log(P[1]/P[0]); ntry=int(sys.argv[2]) if len(sys.argv)>2 else 60000
        for cas,mw,pub in names:
            sx=sigma(cas,nu); L0=np.full((2,ntry),-1e9); L1=L0.copy(); t0=time.time()
            for i in range(ntry):
                T=max(rng.uniform(0,600),5); pr=10**rng.uniform(-6,1); pc=10**rng.uniform(-6,1); ph=rng.random(); wb=10**rng.uniform(-11,0,len(base)); wx=10**rng.uniform(-11,0)
                for k,w in ((0,0.),(1,wx)):
                    hh=1-wb.sum()-w
                    if hh<=0: continue
                    M=1/(hh/2.304+(wb/np.array([MOL[b] for b in base])).sum()+w/mw); H=kb*T/(M*mu*g); n=1e5*Pm/(kb*T)*1e-6; path=math.sqrt(2*math.pi*rp*H)*100
                    # quick reject: level far from the data (the level is mostly set by pr and H)
                    s=(wb*M/np.array([MOL[b] for b in base]))@sb+(w*M/mw)*sx; tau=np.outer(n*path,s)+np.outer((n*hh*M/2.304)**2*path/math.sqrt(2),kc)
                    x=np.log(pr/Pm); z=H*x/(1-np.clip(H*x/rp,-1,.5)); r=rp+z; dr=H*dlnp*(r/rp)**2
                    a=(2*r*dr)[:,None]*(1-np.exp(-tau)); clr=a.sum(0); op=Pm>pc; cl=a[~op].sum(0)+(2*r*dr)[op].sum(); zb=H*math.log(pr/10.); r0=rp+zb/(1-max(min(zb/rp,.5),-1))
                    d=1e6*(r0**2+ph*cl+(1-ph)*clr).reshape(nb,m).mean(1)/rs**2
                    for q in(0,1): (L0,L1)[k][q,i]=-.5*(((S[q][:,2]-d)/S[q][:,3])**2).sum()
            f=lambda L:np.log(np.exp(L-L.max(1)[:,None]).sum(1))+L.max(1)-np.log((L>-1e8).sum(1)); e=[1/((lambda q:(q/q.sum())**2)(np.exp(L1[k]-L1[k].max()))).sum() for k in(0,1)]
            print(p,'published',pub,'| program C ln B',np.round(f(L1)-f(L0),2),'effective draws',np.round(e),'%.0f s'%(time.time()-t0),flush=True)
if __name__=='__main__' and sys.argv[1]=='bayes': bayes()

def linear(K=20000,seed=3):
    """no atmosphere physics: for each molecule the template is ln(cross section) averaged per bin, floored 7 e-folds below its top;
    baseline = level + CH4 template (+ H2O template where the authors use it) ; statistic = smaller of the two chi2 gains (amplitude must be positive), highest over the library"""
    sys.path.insert(0,R+'A'); from life_molecules import S as LIB
    import os; rng=np.random.default_rng(seed); out={}
    for p in PAR:
        S=[spec(p,s) for s in('JExoRES','JexoPipe')]; S=[s[(s[:,0]>CUT[p][0])&(s[:,0]<CUT[p][1])] for s in S]; n=len(S[0]); nu=np.concatenate([np.linspace(1e4/(w+h),1e4/(w-h),40) for w,h in S[0][:,:2]])
        t=lambda s:np.log(s/s.max()+math.exp(-7)).reshape(n,40).mean(1)
        base=np.stack([np.ones(n)]+[t(sigma(b,nu)) for b in PAR[p][3] if b!='CO2'],1); T=[('DMS',t(sigma('DMS',nu)))]
        for name,c in LIB.items():
            if name=='Dimethyl sulfide' or not os.path.exists(R+f'data/nist/{c}.jdx'): continue
            try: x,y=vapour(c); ok=x[0]<=845 and x[-1]>=1990 and x[1]-x[0]>3.5   # only the good laboratory series
            except Exception: ok=False
            if ok: T.append((name,t(sigma(c,nu))))
        d=S[0][:,2]-S[1][:,2]; v=S[0][:,3]**2+S[1][:,3]**2; d=d-(d/v).sum()/(1/v).sum(); rho=1-(d*d/v).sum()/(n-1)
        z=rng.standard_normal((3,K,n)); dat=[]
        for i,s in enumerate(S):
            W=base/s[:,3][:,None]; Q,_=np.linalg.qr(W); y=np.vstack([s[:,2]/s[:,3],math.sqrt(rho)*z[0]+math.sqrt(1-rho)*z[1+i]]); y=y-(y@Q)@Q.T; dat.append((Q,y,s[:,3]))
        G=[]
        for name,tt in T:
            g=[]
            for Q,y,e in dat: x=tt/e; x=x-Q@(Q.T@x); a=y@x/math.sqrt(x@x); g.append(np.where(a>0,a*a,0))
            G.append(np.minimum(*g))
        G=np.array(G); M=G.max(0); i=int(G[:,0].argmax()); pv=(M[1:]>=M[0]).mean(); k=[a for a,_ in T].index('DMS'); se=math.sqrt(pv*(1-pv)/K); out[p]=pv
        chi=[(y[0]**2).sum() for _,y,_ in dat]; print(p,'molecules',len(T),'dof',n-base.shape[1],'chi2 after baseline %.1f %.1f'%tuple(chi),'best',T[i][0],'gain %.1f'%M[0],'chance with search %.4f +- %.4f'%(pv,se),'chance of that one molecule alone %.4f'%(G[i,1:]>=M[0]).mean(),('| DMS gain %.1f alone %.4f'%(G[k,0],(G[k,1:]>=G[k,0]).mean()) if p!='K2-18b' or 'open' in sys.argv else '| DMS hidden'),flush=True)
        if 'open' in sys.argv: print('   any molecule as good as DMS: %.4f'%(M[1:]>=G[k,0]).mean(),end='')
        for f in (1.1,1.2,1.3): print('   errors x%.1f: chance %.4f'%(f,(M[1:]*f*f>=M[0]).mean()),end='')
        print()
    return out
if __name__=='__main__' and sys.argv[1]=='linear':
    o=linear(); x=-2*sum(math.log(max(q,5e-5)) for q in o.values()); from scipy.stats import chi2; print('Fisher over the three: %.1f, chance %.5f'%(x,chi2.sf(x,6)))
