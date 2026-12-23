"""joint double-orbit model: extra eclipses S65, S101 (third star in front), S38 (third star behind); S13 is NOT fitted, only predicted. usage joint.py SIGN STEPS"""
import json,numpy as np,sys,os,time; sys.path.insert(0,'code'); from common import *
SIGN=int(sys.argv[1]) if len(sys.argv)>1 and __name__=='__main__' else 1
I=json.load(open('data/inner_421.json')); Pi,Ti,th=I['P'],I['T0'],np.array(I['th']); RS=695700.; GM=2942.206 # Rsun^3/Msun/d^2 : a^3=GM*M*P^2/4pi^2
def trap(p,d,w,i): return -d*np.clip((w-np.abs(p))/max(i,1e-3),0,1)
ph=lambda t:(t-Ti+Pi/2)%Pi-Pi/2
def tem(p): d,w,i,a,b,c,e,d2=th; return trap(p,d,w,i)+a*np.cos(4*np.pi*p/Pi)+b*np.cos(2*np.pi*p/Pi)+c*np.sin(2*np.pi*p/Pi)+e*np.sin(4*np.pi*p/Pi)+trap(np.abs(p)-Pi/2,d2,w,i)
VAR=os.environ.get('VAR','')
DS={65:.0181/.0181,101:.0153/.0181,38:.0182/.0181,13:.0167/.0181}
if VAR=='cut': K=np.load('data/cut3.npz'); DS={s:float(K[f'd{s}'])/.0181 for s in (65,101,38,13)}
def event(s,x,h=.35,w=1.3,q=2,bw=10):
    q=1 if VAR=='lin' else q
    if VAR=='cut': K=np.load('data/cut3.npz'); t,f=K[f't{s}'],K[f'f{s}']
    else: o=load('421256472',s); t,f=o['t'],o['f']
    g=np.abs(t-x)<w; t,f=t[g],f[g]; r=f-tem(ph(t)); k=(np.abs(t-x)>h)&(np.abs(ph(t))>.115)
    for _ in range(3): c=np.polyfit(t[k]-x,r[k],q); z=r-np.polyval(c,t-x); sd=1.4826*np.median(np.abs(z[k])); k&=np.abs(z)<4*sd
    g=(np.abs(t-x)<.62)&(np.abs(ph(t))>.112)&(np.abs(z)<.05); T,F,E,N=binit(t[g],z[g]/DS[s],bw/1440); return T,F,np.hypot(sd/DS[s]/np.sqrt(N),.0005)
EV={65:event(65,3094.62),101:event(101,4103.63),38:event(38,2355.25,.25),13:event(13,1656.95,.25,bw=30)}
R=json.load(open('data/epoch_RvsEpochParametersSingle_421.json')); tv=np.array([r['obs_time_rv']+r['obs_time_bary_corr']/86400e9 for r in R])-1802.5; rv=np.array([r['radial_velocity'] for r in R]); ev=np.array([r['radial_velocity_error'] for r in R])
NR=40; rr=(np.arange(NR)+.5)/NR; mu=np.sqrt(1-rr**2); u1,u2=(.40,.15) if VAR=='ld' else (.24,.29); Ir=1-u1*(1-mu)-u2*(1-mu)**2; NORM=np.sum(Ir*rr)*2*np.pi/NR
def occ(d,p):  # fraction of a limb darkened unit disk hidden by a disk p at distance d
    d=np.maximum(np.abs(d),1e-6); c=(rr[None]**2+d[:,None]**2-p*p)/(2*rr[None]*d[:,None]); return (np.arccos(np.clip(c,-1,1))*2*Ir*rr).sum(1)/NR/NORM
def area(d,p): # fraction of a uniform disk p hidden behind the unit disk
    d=np.abs(d); o=np.zeros(len(d)); o[d<=1-p]=1; k=(d<1+p)&(d>abs(1-p)); D=d[k]; a=p*p*np.arccos(np.clip((D*D+p*p-1)/(2*D*p),-1,1))+np.arccos(np.clip((D*D+1-p*p)/(2*D),-1,1))-.5*np.sqrt(np.maximum((-D+p+1)*(D+p-1)*(D-p+1)*(D+p+1),0)); o[k]=a/(np.pi*p*p); return o
NAM=['MA','K1','RA','RC','MC','P','T','h','k','cosi','cin','fC','gam','ljit','dOm']
def nu_of(t,P,T,ec,om):
    n0=np.pi/2-om; E0=2*np.arctan(np.sqrt((1-ec)/(1+ec))*np.tan(n0/2)); M=2*np.pi*(t-T)/P+E0-ec*np.sin(E0); E=M+ec*np.sin(M)
    for _ in range(25): E=E-(E-ec*np.sin(E)-M)/(1-ec*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+ec)*np.sin(E/2),np.sqrt(1-ec)*np.cos(E/2)),1-ec*np.cos(E)
def mb(MA,K1):
    f=1.036149e-7*K1**3*Pi; m=.3
    for _ in range(30): m=(f*(MA+m)**2)**(1/3)
    return m
def setup(q):
    d=dict(zip(NAM,q)); ec=d['h']**2+d['k']**2; om=np.arctan2(d['k'],d['h']); MB=mb(d['MA'],d['K1']); Mt=d['MA']+MB+d['MC']; ao=(GM*Mt*d['P']**2/4/np.pi**2)**(1/3); ai=(GM*(d['MA']+MB)*Pi**2/4/np.pi**2)**(1/3); d.update(ec=ec,om=om,MB=MB,ao=ao,ai=ai,aA=ai*MB/(d['MA']+MB),aAB=ao*d['MC']/Mt); return d
def sky(d,t,sign):
    nu,r=nu_of(t,d['P'],d['T'],d['ec'],d['om']); u=nu+d['om']; f=2*np.pi*(t-Ti)/Pi; xA=-d['aA']*np.sin(f); yA=d['aA']*np.cos(f)*d['cin']; x=d['ao']*r*np.cos(u)+sign*xA*np.cos(d['dOm'])-yA*np.sin(d['dOm']); y=d['ao']*r*np.sin(u)*d['cosi']+sign*xA*np.sin(d['dOm'])+yA*np.cos(d['dOm']); return x,y,np.sin(u)  # sin u>0: pair behind third star
def flux(d,t,sign):
    x,y,z=sky(d,t,sign); D=np.hypot(x,y)/d['RA']; p=d['RC']/d['RA']; o=np.zeros(len(t)); k=(D<1+p)
    if k.any():
        fr=k&(z>0); bh=k&(z<0)
        if fr.any(): o[fr]=-(1-d['fC'])*occ(D[fr],p)
        if bh.any(): o[bh]=-d['fC']*area(D[bh],p)
    return o
def lnp(q,sign=None,parts=False):
    sign=SIGN if sign is None else sign; d=setup(q)
    if d['ec']>.7 or not(.05<d['MC']<1.4 and .1<d['RC']<1.5 and 0<=d['cosi']<.1 and 0<=d['fC']<.2 and -1<d['ljit']<4 and 5<d['K1']<70 and .8<d['MA']<2.2 and 1<d['RA']<4 and abs(d['dOm'])<1.6 and abs(d['cin'])<.25): return -np.inf
    L={}
    L['prior']=-.5*(((d['MA']-1.39)/.12)**2+((d['RA']-2.34)/.15)**2+((d['RC']-(.05+.92*d['MC']))/.05)**2)
    k=.125; b=d['ai']*abs(d['cin'])/d['RA']; aR=d['ai']/d['RA']
    if b>.87: return -np.inf
    T14=Pi/np.pi*np.arcsin(min(1,np.sqrt((1+k)**2-b*b)/aR)); T23=Pi/np.pi*np.arcsin(min(1,np.sqrt((1-k)**2-b*b)/aR)); L['inner']=-.5*(((T14-.2108)/.004)**2+((T23/T14-.74)/.04)**2)
    L['astro']=-.5*((.9643/215.032*(d['aAB']-d['fC']*d['ao'])-.12607)/.0092)**2
    for s in (65,101,38): T,F,E=EV[s]; r=(F-flux(d,T,sign))/E; L[s]=-.5*np.sum(r*r)
    nu,_=nu_of(tv,d['P'],d['T'],d['ec'],d['om']); Ko=2*np.pi*d['aAB']*RS/86400/d['P']/np.sqrt(1-d['ec']); Ko=2*np.pi*d['aAB']*RS/86400/d['P']/np.sqrt(1-d['ec']**2); m=d['gam']-d['K1']*np.sin(2*np.pi*(tv-Ti)/Pi)+Ko*(np.cos(nu+d['om'])+d['ec']*np.cos(d['om'])); v=ev**2+np.exp(2*d['ljit']); L['rv']=-.5*np.sum((rv-m)**2/v+np.log(v)); L['j']=-.5*(d['dOm']/.5)**2*0
    s=sum(L.values()); return L if parts else (s if np.isfinite(s) else -np.inf)
if __name__=='__main__':
    n=int(sys.argv[2]); rng=np.random.default_rng(3+SIGN+len(VAR)*17); W=44; nd=len(NAM); from scipy.optimize import minimize
    best=(-np.inf,None); t0=time.time()
    for ci in (.018,.024,.028):
        for h,k in ((-.1,.15),(-.2,-.3),(-.1,.4)):
            q0=np.array([1.39,33,2.34,.65,.66,77.616,3094.62-(.18*SIGN),h,k,ci,.06,.02,-3.,2.2,0.]); st=np.array([.05,2,.05,.05,.05,.01,.05,.08,.1,.003,.03,.01,1,.2,.1]); r=minimize(lambda x:-lnp(q0+x*st) if np.isfinite(lnp(q0+x*st)) else 1e9,np.zeros(nd),method='Nelder-Mead',options=dict(maxfev=3500,xatol=1e-3,fatol=1e-2,adaptive=True))
            if -r.fun>best[0]: best=(-r.fun,q0+r.x*st)
    print('sign',SIGN,'best start',best[0],'%.0f s'%(time.time()-t0),flush=True)
    X=best[1]+rng.normal(size=(W,nd))*np.array([.02,.5,.02,.01,.01,.001,.01,.02,.02,.0005,.01,.002,.3,.05,.03])*.5; Lp=np.array([lnp(x) for x in X]); 
    for i in range(W):
        while not np.isfinite(Lp[i]): X[i]=best[1]+rng.normal(size=nd)*1e-3*np.abs(best[1]); X[i,5:7]=best[1][5:7]+rng.normal(size=2)*1e-3; Lp[i]=lnp(X[i])
    C=[];CL=[]
    for it in range(n):
        for A,B in ((slice(0,W//2),slice(W//2,W)),(slice(W//2,W),slice(0,W//2))):
            XB=X[B]; idx=np.arange(W)[A]
            for i in idx:
                if rng.random()<.5: z=(rng.random()+1)**2/2; j=rng.integers(len(XB)); y=XB[j]+z*(X[i]-XB[j]); lj=(nd-1)*np.log(z)
                else: a,b=rng.choice(len(XB),2,replace=False); y=X[i]+(1. if rng.random()<.1 else 2.38/np.sqrt(2*nd))*(XB[a]-XB[b])+rng.normal(size=nd)*1e-6; lj=0
                l=lnp(y)
                if np.log(rng.random())<l+lj-Lp[i]: X[i]=y; Lp[i]=l
        if it%10==0: C.append(X.copy()); CL.append(Lp.copy())
        if it%250==0: print(it,'max %.1f med %.1f'%(Lp.max(),np.median(Lp)),'%.0f s'%(time.time()-t0),flush=True); np.savez(f'data/chain_{SIGN}{VAR}.npz',C=np.array(C),L=np.array(CL),best=best[1])
    np.savez(f'data/chain_{SIGN}{VAR}.npz',C=np.array(C),L=np.array(CL),best=best[1]); print('RESULT done',flush=True)
