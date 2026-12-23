# Area law, program 1. Before the cut: aligned-spin 22-mode IMRPhenomT table fitted ONLY to samples t < t_peak - cut (time domain, sub-block of the noise covariance);
# after the start: ONE damped tone fitted only to samples t >= t_peak + X Mf. Strain reading, whitening, waveform table, sampler: imported from core.py, the second program of the earlier note.
import sys,os; [os.environ.setdefault(k,'2') for k in ('OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS')]
HA=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); RD=os.environ.get('AREA_RINGDOWN',HA+'/ringdown/second'); sys.path.insert(0,RD+'/code')
import core; from core import *
CH=np.linspace(0,.98,33); DY=.05; YR=np.arange(-52,53)*DY            # final spin grid; ln(area) grid relative to a centre
TG={t['name']:t for t in json.load(open(RD+'/../data/targets.json'))}
N9='GW250331_013448 GW250813_021200 GW251116_232221 GW250727_180329 GW251105_125919 GW250904_102208 GW251117_213833 GW250727_200148 GW250904_033307'.split()
CUTS=(40.,0.); STARTS=(5.,7.,10.,13.)
s1=lambda a: np.sqrt(np.maximum(0,1-a*a))
def lnA(M,a): return np.log(M*M*(1+s1(a))/2)                            # ln of (irreducible mass)^2, area = 16 pi exp(lnA), solar masses, detector frame
_r=np.random.default_rng(0); _a=_r.random((400000,2)); _z=_a*_r.uniform(-1,1,(400000,2))
_sp={}
def lnA0(M,q,c,spin='min',rng=None):
    m1=M/(1+q); m2=M-m1
    if spin=='min': a=np.abs(c)[:,None]*np.ones(2)                      # smallest spins the data allow = largest area before = hardest for the law
    else:                                                               # LVK: magnitudes uniform in 0..1, directions isotropic, given the measured aligned part
        if not _sp: x=_z.mean(1); o=np.argsort(x); _sp.update(x=x[o],a=_a[o])
        i=np.searchsorted(_sp['x'],c)+rng.integers(-300,300,len(c)); a=_sp['a'][np.clip(i,0,len(_sp['x'])-1)]
    return np.log(m1**2*(1+s1(a[:,0]))/2+m2**2*(1+s1(a[:,1]))/2)
def ring(dets,t0,c0,r=1,dur=.1):
    """log likelihood on (ln final area, final spin): [0] amplitude prior flat in the tone's loudness (neutral: noise alone favours nothing), [1] flat in amplitude"""
    w,t=kerr(CH); LA=c0+YR; M=np.exp(LA/2)[:,None]/np.sqrt((1+s1(CH))/2)[None]; f=(w[None]/M/MS/2/np.pi).ravel(); u=(t[None]*M*MS).ravel(); o=[0,0]; R=[]
    for d,a in zip(dets,t0):
        tt,y,Li=d.white(r,a,a+dur); e=np.exp((-1/u+2j*np.pi*f)*(tt-a)[:,None]); X=Li@e.real; Z=Li@e.imag; l,r2,_=lnmarg(y,X,Z); A=(X**2).sum(0); C=(Z**2).sum(0); B=(X*Z).sum(0)
        n=r2/2+np.log(ive(0,r2/4)); vis=f<1500; o[0]=o[0]+np.where(vis,n,0); o[1]=o[1]+np.where(vis,l,-50); R.append(r2)
    k=int(np.argmax(sum(R))); return np.array(o).reshape(2,len(LA),len(CH)).astype(np.float32),np.sqrt([x[k] for x in R]),(f[k],u[k])
def pre(dets,wv,b,cut,rng,nit=420):
    M=mtot(b[0],b[1])*MS; tp=b[3:5]; L=Like(dets,wv,4,[(-1.2,a-cut*M) for a in tp]); P=ball(b,40,rng,np.array([2.,.1,.1,.001,.001])); 
    f=lambda P: np.where((np.abs(P[:,3:5]-tp)<.03).all(1),L.post(P),-np.inf); C,a=stretch(f,P,nit,rng,.35,4); X=C.reshape(-1,C.shape[2]); _,R=L(b[None],True); return X[:,:3],float(np.sqrt(R.sum())),float(rhat(C)[:3].max())
def analyse(dets,Mc0,rng,cuts=CUTS,starts=STARTS,given=None):
    wv=Wave(T)
    if given is None: b,snr,_,_=fitgr(dets,wv,Mc0,rng)
    else:                                                               # same noise, same signal before the peak, other ring: peak times fitted again, starting from the relativity twin
        L=Like(dets,wv,4,[(-1.2,.12)]*2); C,_=stretch(L.post,ball(given['b'],30,rng,np.array([2.,.1,.1,.0008,.0008])),150,rng,.4,2); X=C.reshape(-1,C.shape[2]); b=X[X[:,-1].argmax(),:-1]; snr=np.sqrt(L(b[None],True)[1][:,0])
    M=float(mtot(b[0],b[1])); mf,xf=final(b[1:2],b[2:3]); Mf=float(M*mf[0]); o=dict(b=b,snr=snr,Mf=Mf,xf=float(xf[0]),M=M); c0=float(lnA(Mf,xf[0]))-.45; c0=round(c0/DY)*DY; o['c0']=c0
    if given is None:
        for c in cuts: o[f'P{c:g}'],o[f'snrP{c:g}'],o[f'rh{c:g}']=pre(dets,wv,b,c,rng)
    for x in starts: o[f'R{x:g}'],o[f'snrR{x:g}'],o[f'pk{x:g}']=ring(dets,b[3:5]+x*Mf*MS,c0)
    return o
def load(n): return [Det(n,i,TG[n]['gps']) for i in ('H1','L1')]
def inject(det,toff,fun):
    o=copy.copy(det); o.st={}; t=det.t0+np.arange(len(det.x))/4096; j=abs(t-toff)<3; x=det.x.copy(); x[j]+=fun(t[j]-toff); w=abs(t-toff)<12; x=np.where(w,x,0)  # filters need only the neighbourhood
    i0,i1=np.flatnonzero(w)[[0,-1]]; i0+=(-i0)%4; x=x[i0:i1+1]
    for r in (4,1): R=det.stream(r)[2]; y=decim(hp(x),r,.41*4096/r)[::r]; o.st[r]=(t[i0:i1+1][::r]-toff,y,R)
    o.x=None; return o
def truth(q,c,A,mode):
    """final hole with area ratio A: mode 'spinless' = final spin 0 (hardest to notice), 'same' = spin as in relativity"""
    mf,xf=final(q,c); M=1.; a0=np.exp(lnA0(np.ones(1),q,c))[0]; x=float(xf[0]) if mode=='same' else 0.; m=np.sqrt(A*a0*2/(1+s1(x))); w,t=kerr(np.array([x,xf[0]])); return float((w[0]/m)/(w[1]/mf[0])-1),float((t[0]*m)/(t[1]*mf[0])-1)
TR={'G':None,'B0':(1.,'spinless'),'B1':(1.,'same'),'C0':(.8,'spinless'),'C1':(.8,'same'),'D0':(.5,'spinless'),'D1':(.5,'same')}
def draw(n,rng,base,snr,frac,wv):
    q=np.array([(rng.uniform(.5**3,1))**(1/3)]); c=np.array([np.clip(rng.normal(.05,.09),-.6,.6)]); return dict(q=q,c=c,Mc=base*np.exp(rng.normal(0,.03)),toff=rng.choice([-1,1])*rng.uniform(16,230),ph=rng.uniform(0,2*np.pi,2),tp=rng.uniform(-.004,.004,2),snr=snr,frac=frac)
def signal(dets,wv,s,tr):
    df,dt=(0.,0.) if TR[tr] is None else truth(s['q'],s['c'],*TR[tr]); M=mtot(np.array([s['Mc']]),s['q']); o=[]
    for k,d in enumerate(dets):
        g=lambda t,df=df,dt=dt: (np.exp(1j*s['ph'][k])*wv.modes(M,s['q'],s['c'],np.array([df]),np.array([dt]),(t-s['tp'][k])[None,:])[0]).real*np.exp(-np.maximum(0,(-(t+1.9))/.1))
        t,_,Li=d.white(4,-1.2,.12); a=s['snr']*s['frac'][k]/np.sqrt(((Li@g(t,0.,0.))**2).sum()); o.append(inject(d,s['toff'],lambda t: a*g(t)))   # loudness set by the relativity signal, so the part before the peak is the same for all truths
    m1=M/(1+s['q']); mf,xf=final(s['q'],s['c']); yt=float(lnA(M*mf,xf)[0]-lnA0(M,s['q'],s['c'])[0]); return o,(yt if TR[tr] is None else float(np.log(TR[tr][0]))),(df,dt)
Y=np.arange(-30,31)*DY                                                # ln(area after / area before), flat prior on [-1.5,1.5]
def Ly(o,start,cut,spin='min',kind=0,flatM=False,rng=None,P=None,seed=5):
    """log likelihood of y = ln(A_after/A_before) for one event"""
    rng=np.random.default_rng(seed); X=o[f'P{cut:g}'] if P is None else P; M=mtot(X[:,0],X[:,1]); a=lnA0(M,X[:,1],X[:,2],spin,rng); R=o[f'R{start:g}'][kind].astype(float); LA=o['c0']+YR
    if flatM: R=R+(LA[:,None]/2-.5*np.log((1+s1(CH))/2)[None])          # prior flat in final mass instead of flat in ln area
    m=R.max(); r=np.log(np.exp(R-m).mean(1)); v=np.exp(np.interp(a[None]+Y[:,None],LA,r)-r.max()).mean(1); return np.log(v+1e-300)+r.max()+m
def summ(L):
    p=np.exp(L-L.max()); p[[0,-1]]*=.5; c=np.r_[0,np.cumsum((p[1:]+p[:-1])/2)]; c/=c[-1]; q=np.interp([.05,.5,.95],c,Y); P0=np.interp(0,Y,c); return q,P0
