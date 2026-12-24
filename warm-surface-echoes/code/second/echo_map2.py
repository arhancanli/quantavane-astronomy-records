"""Program 2 for the map, written apart from program 1: IMRPhenomD, mean noise spectrum from 8 s pieces (Blackman), everything before 0.45 of the echo time is CUT instead of subtracting the merger, phase free in EACH detector,
barrier in closed form (Fermi step at the main tone), echo time flat over the 5-95 per cent range of the posterior. python echo_map2.py [off|on]  ('on' reads the event windows)"""
import sys,os,json,numpy as np,lal,lalsimulation as ls
from scipy.special import ive
R0=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; W=R0+'map/'; STR=os.environ.get('ECHO_STRAIN',R0+'data/strain').split(':'); ev=json.load(open(R0+'data/ev.json'))
NAMES='GW250114_082203 GW240920_124024 GW230814_230901 GW250207_115645 GW231226_101520 GW241127_061008 GW240621_195059 GW240615_113620 GW250813_021200 GW241225_082815'.split(); KS=(-10,0,10,20,30); SG=(1,-1); G=4.925490947641267e-6; T=16; n=T*4096; f=np.arange(n//2+1)/T; b=(f>25)&(f<800); A=np.array([0,.03,.05,.07,.09,.11,.14,.18,.24,.35]); NS=160; FT=lambda v:np.fft.ifft(np.r_[v,np.zeros(n-len(f))])*4096
def lens(M,a,k): s=np.sqrt(1-a*a); return 4*M*G*(1+1/s)*(np.log(1.8*M*9.1361e37)-k*2.302585)
def spec(x,t0,gps):
    m=8*4096; w=np.blackman(m); P=np.array([abs(np.fft.rfft((x[i:i+m]-x[i:i+m].mean())*w))**2 for i in range(0,len(x)-m+1,m//2) if abs(t0+(i+m/2)/4096-gps)>9 and x[i:i+m].std()>0]); r=(P[:,200:4000]/np.median(P,0)[200:4000]).mean(1); return np.interp(f,np.arange(m//2+1)/8.,P[r<2*np.median(r)].mean(0)*2/(4096*(w**2).sum()))
def one(nm,seed):
    rg=np.random.default_rng(seed); P=np.load(W+f'post/{nm}.npz'); Ms,as_=P['final_mass'],P['final_spin']; M,a=np.median(Ms),np.median(as_); m1,m2,c=(float(np.median(P[q])) for q in ('mass_1','mass_2','chi_eff')); gps=ev[nm]['gps']; D={}
    for d in ('H1','L1'):
        for p in STR:
            p=f'{p}/{nm}_{d}.npz'
            if os.path.exists(p): z=np.load(p); D[d]=(np.nan_to_num(z['x']),float(z['t0'])); break
    hp,_=ls.SimInspiralChooseFDWaveform(m1*lal.MSUN_SI,m2*lal.MSUN_SI,0,0,c,0,0,c,1e9*lal.PC_SI,0,0,0,0,0,1/T,20,2048.,20,None,ls.IMRPhenomD); h=np.zeros(len(f),complex); q=hp.data.data; k=min(len(q),len(h)); h[:k]=q[:k]; h[~b]=0
    w=2*np.pi*f*M*G; wr=1.5251-1.1568*(1-a)**.1292; wi=wr/2/(.7+1.4187*(1-a)**-.499); s=np.sqrt(1-a*a); rp=1+s; k_=w-a/rp; TH=s/rp/4/np.pi; hk={g:h*np.sqrt(1/(1+np.exp(np.clip(np.pi*(w-wr)/wi,-60,60))))*np.exp(-abs(k_)/2/TH+1j*g*k_/np.pi/TH*np.log(np.maximum(abs(k_),1e-12))) for g in SG}
    S={d:spec(x,t0,gps) for d,(x,t0) in D.items()}; F={}
    for d,(x,t0) in D.items(): # the merger itself: time, size, phase
        i=int(round((gps-t0-8)*4096)); X=np.fft.rfft(x[i:i+n]*np.hanning(n)**.25)/4096; N=4*np.sum(abs(h[b])**2/S[d][b])/T; Y=FT(np.where(b,4*X*np.conj(h)/S[d],0)); j=np.arange(int(7.8*4096),int(8.2*4096)); j=j[np.argmax(abs(Y[j]))]; F[d]=(abs(Y[j])/N,t0+(i+j)/4096,np.angle(Y[j]))
    lo=max(t0 for _,t0 in D.values())+10; hi=min(t0+len(x)/4096 for x,t0 in D.values())-10; ref=min(v[1] for v in F.values()); grid=np.array([u for u in np.arange(lo-ref,hi-ref,.9) if abs(u)>9]); sh=rg.choice(grid,min(NS*2,len(grid)),replace=False); Z={}; tt=np.arange(n)/4096-8
    def view(cen,inj=None): # filtered data at every depth and sign: |z| per detector on 81 times
        o=np.zeros((len(KS),2,len(D),81),complex); big=0
        for u,(d,(x,t0)) in enumerate(D.items()):
            i=int(round((F[d][1]+cen-t0-8)*4096)); y=x[i:i+n].copy()
            if len(y)<n or i<0: return None
            e=(F[d][1]+cen-t0-8)*4096/4096-i/4096
            if inj: y=y+inj[0]*F[d][0]*np.fft.irfft(hk[1]*np.exp(-2j*np.pi*f*(8+e+lens(inj[2],inj[3],inj[1]))+1j*(F[d][2]+inj[4])),n)*4096
            y=np.fft.irfft(np.where(b,np.fft.rfft((y-y.mean())*np.clip((8-abs(tt))/1.,0,1)**.5)/np.sqrt(S[d]),0),n)
            for ik,k in enumerate(KS):
                L=lens(Ms,as_,k); t1,t2=np.percentile(L,[5,95]); X=np.fft.rfft(y*.5*(1+np.tanh((tt-.45*lens(M,a,k))/(.012 if k<15 else .004)))); tq=np.linspace(t1,t2,81)
                for ig,g in enumerate(SG): v=np.where(b,hk[g]/np.sqrt(S[d]),0); N=4*np.sum(abs(v)**2)/T; Y=FT(4*X/4096*np.conj(v))/np.sqrt(N); o[ik,ig,u]=np.interp((8+e+tq)*4096,np.arange(n),Y.real)+1j*np.interp((8+e+tq)*4096,np.arange(n),Y.imag); big=max(big,abs(o[ik,ig,u]).max())
        return o,big
    rho=np.array([[F[d][0]*np.sqrt(4*np.sum(abs(hk[g][b])**2/S[d][b])/T) for d in D] for g in SG]); B=[]
    for u in sh:
        v=view(u)
        if v and v[1]<6: B.append(v[0])
        if len(B)==NS: break
    B=np.array(B); ac=np.zeros((2,len(D),2*4096),complex)
    for ig,g in enumerate(SG):
        for u,d in enumerate(D): v=np.where(b,abs(hk[g])**2/S[d],0); Y=FT(4*v)/np.sqrt(4*np.sum(v)/T); ac[ig,u]=np.r_[Y[-4096:],Y[:4096]]
    out=np.zeros((len(KS),2,len(A),len(B))); lk=lambda z,r,x:np.log(np.mean(np.exp(sum(np.log(ive(0,x*r[u]*abs(z[...,u,:])))+x*r[u]*abs(z[...,u,:])-(x*r[u])**2/2 for u in range(len(r)))),-1)); pi=rg.integers(len(Ms),size=len(B)); ph=np.exp(2j*np.pi*rg.random((len(B),1,1)))
    on=view(0.) if MODE=='on' else None; oo=np.zeros((len(KS),2))
    for ik,k in enumerate(KS):
        L=lens(Ms,as_,k); t1,t2=np.percentile(L,[5,95]); tq=np.linspace(t1,t2,81); jj=np.clip(np.round((tq[None]-L[pi][:,None])*4096).astype(int)+4096,0,8191)
        for ig in (0,1):
            sg=np.stack([ac[ig,u][jj]*F[d][0] for u,d in enumerate(D)],1)*ph
            for ia,x in enumerate(A): out[ik,ig,ia]=lk(B[:,ik,ig]+x*sg,rho[ig],.1)
            if on: oo[ik,ig]=lk(on[0][ik,ig][None],rho[ig],.1)[0]
    rec=[]
    if nm in NAMES[:3]: # echoes in raw strain, sizes read back
        for ik,k in enumerate(KS):
            for r in range(5):
                i=rg.integers(len(Ms)); v=view(float(sh[r]),(.3,k,Ms[i],as_[i],rg.uniform(0,6.28)))
                if v: AA=np.linspace(0,.6,61); rec.append((k,float(AA[np.argmax([lk(v[0][ik,0][None],rho[0],x)[0] for x in AA])]/.3)))
    return out,oo,rho,rec
def cls(Td,t):
    c=(Td<=t).mean(1); r=np.minimum.accumulate(c/max(c[0],1e-9)); i=np.nonzero(r<=.1)[0]
    if not len(i): return np.inf
    i=i[0]; u,v=np.log(max(r[i-1],1e-4)),np.log(max(r[i],1e-4)); return A[i-1]+(A[i]-A[i-1])*(u-np.log(.1))/(u-v)
if __name__=='__main__':
    MODE=sys.argv[1]; NT=3000; rg=np.random.default_rng(77); TT=0; OO=0; rec=[]; res={}
    for q,nm in enumerate(NAMES): o,oo,rho,r=one(nm,300+q); TT=TT+o[...,rg.integers(o.shape[-1],size=NT)]; OO=OO+oo; rec+=r; print('%-18s stretches %d loudness + %.1f - %.1f'%(nm,o.shape[-1],*np.sqrt((rho**2).sum(1))),flush=True)
    for ik,k in enumerate(KS):
        for ig,g in enumerate('+-'): e=np.percentile([cls(TT[ik,ig],t) for t in TT[ik,ig,0,:400]],[16,50,84]); l=cls(TT[ik,ig],OO[ik,ig]) if MODE=='on' else None; res[f'{k}{g}']=dict(expected=e.tolist(),limit=l); print('10^%d Planck lengths, sign %s: noise alone %.3f (%.3f-%.3f)'%(k,g,e[1],e[0],e[2])+(' | limit %.3f'%l if l else ''),flush=True)
    for k in KS: v=[x[1] for x in rec if x[0]==k]; print('raw strain echo 0.3 at 10^%d: n %d found/true median %.2f'%(k,len(v),np.median(v)))
    json.dump(res,open(W+f'prog2_{MODE}.json','w')); print('RESULT program 2',MODE)
