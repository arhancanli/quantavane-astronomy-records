import sys,os; [os.environ.setdefault(k,'2') for k in ('OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS')]
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *; import core
from scipy.interpolate import RegularGridInterpolator
XS=(0.,4.,7.,10.,13.,16.,20.); DF=np.linspace(-.4,.4,41); DT=np.linspace(-.8,2,57)
TG={t['name']:t for t in json.load(open(H+'/../data/targets.json'))}
def kerrpred(C,wv): X=C.reshape(-1,C.shape[2]); mf,xf=final(X[:,1],X[:,2]); M=mtot(X[:,0],X[:,1])*mf*MS; w,t=kerr(xf); return w/M/2/np.pi,t*M,M,xf
def ds(dets,t0,fk,tk,rng,flatq=False):
    fg=np.median(fk)*np.geomspace(.5,1.7,44); tg=np.median(tk)*np.geomspace(.12,4.,40); F,U=np.meshgrid(fg,tg,indexing='ij'); f=F.ravel(); u=U.ravel(); L=0; L2=0; R=[]
    for d,a in zip(dets,t0):
        t,y,Li=d.white(4,a,a+.1); z=np.exp(-(t-a)[:,None]/u+2j*np.pi*f*(t-a)[:,None]); l,r2,lq=lnmarg(y,Li@z.real,Li@z.imag); L=L+l; L2=L2+lq; R.append(r2.reshape(F.shape))
    k=rng.choice(len(fk),300); out=[]
    for l in (L,L2):
        I=RegularGridInterpolator((np.log(fg),np.log(tg)),l.reshape(F.shape),bounds_error=False,fill_value=-60.); a=np.log(fk[k])[:,None,None]+np.log1p(DF)[None,:,None]; b=np.log(tk[k])[:,None,None]+np.log1p(DT)[None,None,:]; a,b=np.broadcast_arrays(a,b); v=I(np.stack([a,b],-1)); m=v.max(); out.append(np.log(np.exp(v-m).mean(0)+1e-300)+m)
    R=np.array(R); j=np.unravel_index(L.argmax(),F.shape); return out[0],out[1],np.sqrt(R[:,j[0],j[1]]),(fg[j[0]],tg[j[1]])
def analyse(dets,Mc0,out,rng,tab=T,t0s=(0.,0.),full=True,label=''):
    T0=time.time(); wv=Wave(tab); b,snr,Xg,Lf=fitgr(dets,wv,Mc0,rng,t0s=t0s); tp=b[3:3+len(dets)]; P0=b.copy(); mf,xf=final(b[1:2],b[2:3]); Mf=float(mtot(b[0],b[1])*mf[0]*MS); t10=tp+10*Mf
    L1=Like(dets,wv,4,[(-1.2,a) for a in t10]); C1,a1=stretch(L1.post,ball(b,40,rng,np.array([2.,.08,.08]+[.0008]*len(dets))),500,rng); fk,tk,Mk,xk=kerrpred(C1,wv)
    A=[];A2=[];SR=[];pk=[]
    for X in XS: o=ds(dets,tp+X*Mf,fk,tk,rng); A.append(o[0]);A2.append(o[1]);SR.append(o[2]);pk.append(o[3])
    r=dict(best=b,snr=snr,Mf=Mf,xf=xf,rh1=rhat(C1),A=np.array(A),A2=np.array(A2),snrX=np.array(SR),peak=np.array(pk),fk=fk[::7],tk=tk[::7],q1=C1[:,:,1].ravel()[::7])
    if full:
        P=np.c_[ball(b,56,rng,np.array([1.5,.08,.08]+[.0005]*len(dets))),rng.normal(0,.05,56),rng.normal(.05,.15,56)]; CB,a=stretch(Lf.post,P,900,rng,.4,6); r['B']=CB.reshape(-1,CB.shape[2]).astype(np.float32); r['rhB']=rhat(CB)
        _,R=Lf(b[None],True)
    np.savez_compressed(out,**r); print(label or out.split('/')[-1],'snr',snr.round(1),'net %.1f'%np.sqrt((snr**2).sum()),'snr after 10M %.1f'%np.sqrt((r['snrX'][3]**2).sum()),'Mf %.1f xf %.2f'%(Mf/MS,xf[0]),'drift1 %.2f'%r['rh1'].max(),'driftB %.2f'%(r['rhB'].max() if full else 0),'%.0f s'%(time.time()-T0),flush=True); return r
def load(n): return [Det(n,i,TG[n]['gps']) for i in ('H1','L1')]
def draw(n,rng,snr,tab,dets,base,dt=0.):
    """relativity signal like event n, scaled to network SNR 'snr', real off-source noise"""
    q=np.array([(rng.uniform(.5**3,1))**(1/3)]); c=np.array([np.clip(rng.normal(.05,.09),-.6,.6)]); Mc=TG[n]['Mc']*(1+TG[n]['z'])*np.exp(rng.normal(0,.03)) if base is None else base[0]*np.exp(rng.normal(0,.03)); wv=Wave(tab); toff=rng.choice([-1,1])*rng.uniform(12,235); frac=np.array(base[5]) if base is not None and len(base)>5 else np.ones(2)/2**.5; o=[]
    tp=rng.uniform(-.004,.004,2)
    for k,d in enumerate(dets):
        ph=rng.uniform(0,2*np.pi); g=lambda t,s=1.,ph=ph,k=k: s*(np.exp(1j*ph)*wv.modes(mtot(np.array([Mc]),q),q,c,np.zeros(1),np.array([dt]),(t-tp[k])[None,:])[0]).real*np.exp(-np.maximum(0,(-(t+1.9))/.1))
        t,y,Li=d.white(4,-1.2,.12); s=snr*frac[k]/np.sqrt(((Li@g(t))**2).sum()); o.append(inject(d,toff,lambda t,s=s,g=g: g(t,s)))
    return o,Mc,dict(q=q[0],chi=c[0],Mc=Mc,toff=toff)
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='on':
        for n in sys.argv[2:]:
            fn=f'{D}/on_{n}.npz'
            if not os.path.exists(fn): d=load(n); analyse(d,TG[n]['Mc']*(1+TG[n]['z']),fn,np.random.default_rng(11),label=n+' nan %.3f'%max(x.bad for x in d))
    if mode=='inj':   # inj tag seed0 seed1 table dt names...
        tag,s0,s1,tb,dt=sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),sys.argv[5],float(sys.argv[6]); tab=dict(np.load(f'{D}/table_{tb}.npz')); DD={}
        for sd in range(s0,s1):
            for n in sys.argv[7:]:
                fn=f'{D}/inj/{tag}_{n}_{sd}.npz'; os.makedirs(D+'/inj',exist_ok=True)
                if os.path.exists(fn): continue
                if n not in DD: DD.clear(); core.Det.white.__defaults__[0].clear(); DD[n]=load(n)
                z=np.load(f'{D}/on_{n}.npz'); snr=float(np.sqrt((z['snr']**2).sum())); rng=np.random.default_rng([sd,abs(hash(n))%1000 if False else sum(map(ord,n))]); o,Mc,tr=draw(n,rng,np.sqrt(max(snr**2-4,25)),tab,DD[n],[*z['best'][:5],z['snr']/snr],dt); analyse(o,Mc*np.exp(rng.normal(0,.04)),fn,rng,label=f'{tag} {n} {sd} q {tr["q"]:.2f} chi {tr["chi"]:+.2f}')
