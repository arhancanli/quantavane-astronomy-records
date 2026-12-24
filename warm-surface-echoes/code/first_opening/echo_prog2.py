# Program 2, written separately: IMRPhenomD, mean-Welch noise from 8 s pieces, merger removed by a time cut (no subtraction), phase free in EACH detector, uniform delay +-6%, barrier in the WKB form fitted to nothing,
# limits by Bayes with a flat prior and by injections made in the raw strain. usage: rw | off NAME.. | on NAME..
import sys,os,json,numpy as np,lal,lalsimulation as ls
from scipy.special import ive
from scipy.integrate import solve_ivp
Hq=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; ev=json.load(open(Hq+'data/ev.json')); G=4.925490947641267e-6; T=16; n=T*4096; f=np.arange(n//2+1)/T; b=(f>25)&(f<800)
def rw_gamma(w,L=2): # Schwarzschild transmission from the Regge-Wheeler equation: independent of the Teukolsky code
    r_of=lambda x:_inv(x); V=lambda r:(1-2/r)*(L*(L+1)/r**2-6/r**3)
    def rhs(x,y): r=y[2]; return [y[1],(V(r)-w*w)*y[0],1-2/r]
    r0=2+1e-9; x0=r0+2*np.log(r0/2-1); s=solve_ivp(rhs,(x0,x0+900),[1+0j,-1j*w,r0+0j],rtol=1e-10,atol=1e-14); y=s.y[:,-1]; bi=(y[0]-y[1]/(1j*w))/2; return 1/abs(bi)**2
def get(nm):
    o={}
    for d in ('H1','L1'):
        for p in (Hq+f'data/strain/{nm}_{d}.npz',Hq+f'data/strain/{nm}_{d}.npz'):
            if os.path.exists(p): q=np.load(p); o[d]=(np.nan_to_num(q['x']),float(q['t0'])); break
    return o
def spec(x,t0,gps):
    m=8*4096; w=np.blackman(m); P=[]
    for i in range(0,len(x)-m+1,m//2):
        c=t0+(i+m/2)/4096
        if abs(c-gps)>9 and x[i:i+m].std()>0: P.append(abs(np.fft.rfft((x[i:i+m]-x[i:i+m].mean())*w))**2)
    P=np.array(P); tot=np.array([(p[200:4000]/np.median(P,0)[200:4000]).mean() for p in P]); P=P[tot<2*np.median(tot)]; return np.interp(f,np.arange(m//2+1)/8.,P.mean(0)*2/(4096*(w**2).sum()))
def run(nm,centres,inj=None,rg=None):
    e=ev[nm]; z=1+e['redshift'][0]; m1,m2=e['mass_1_source'][0]*z,e['mass_2_source'][0]*z; Mf=e['final_mass_source'][0]*z; c=e['chi_eff'][0]; eta=m1*m2/(m1+m2)**2; a=min(.686+.55*c-.9*(.25-eta),.88)   # simple own spin rule
    hp,_=ls.SimInspiralChooseFDWaveform(m1*lal.MSUN_SI,m2*lal.MSUN_SI,0,0,c,0,0,c,1e9*lal.PC_SI,0,0,0,0,0,1/T,20,2048.,20,None,ls.IMRPhenomD); h=np.zeros(len(f),complex); q=hp.data.data; k=min(len(q),len(h)); h[:k]=q[:k]; h[~b]=0
    w=2*np.pi*f*Mf*G; wr=1.5251-1.1568*(1-a)**.1292; wi=wr/2/(.7+1.4187*(1-a)**-.499); s=np.sqrt(1-a*a); rp=1+s; k_=w-a/rp; R=np.sqrt(1/(1+np.exp(np.clip(np.pi*(w-wr)/wi,-60,60)))); he=h*R*np.exp(-np.pi*abs(k_)*2*rp/s*1.)   # 1/(2 T_H)=2 pi rp/s
    dt=4*Mf*G*(1+1/s)*np.log(Mf*1.8*9.1366e37); D=get(nm); S={d:spec(x,t0,e['gps']) for d,(x,t0) in D.items()}; out=[]
    # merger: time, phase and size per detector
    M={}
    for d,(x,t0) in D.items():
        i=int(round((e['gps']-t0-8)*4096)); X=np.fft.rfft(x[i:i+n]*np.hanning(n)**.25)/4096; N=4*np.sum(abs(h[b])**2/S[d][b])/T; Y=np.fft.ifft(np.r_[np.where(b,4*X*np.conj(h)/S[d],0),np.zeros(n-len(f))])*4096; j=np.arange(int(7.8*4096),int(8.2*4096)); j=j[np.argmax(abs(Y[j]))]; M[d]=(abs(Y[j])/N,t0+(i+j)/4096,np.angle(Y[j]),np.sqrt(N))
    ref=M[list(M)[0]][1]
    for cen in centres: # cen = shift of the whole analysis relative to the merger, s
        r=[]; ph=rg.uniform(0,2*np.pi) if rg is not None else 0; dl=dt*(1+(rg.uniform(-.03,.03) if rg is not None else 0))
        for d,(x,t0) in D.items():
            A,tm,p0,_=M[d]; tq=tm+cen; i=int(round((tq-t0-8)*4096)); y=x[i:i+n]
            if len(y)<n: r=None; break
            y=y.copy(); t=np.arange(n)/4096-8+(i/4096+t0+8-tq); 
            if inj: y=y+inj*A*np.fft.irfft(he*np.exp(-2j*np.pi*f*(8+dl-(i/4096+t0+8-tq))+1j*(p0+ph)),n)*4096
            y=y-y[(t>.2)&(t<7)].mean(); X=np.fft.rfft(np.fft.irfft(np.where(b,np.fft.rfft(y*np.where(abs(t)<7.5,1,0)*(.5*(1+np.cos(np.pi*np.clip(abs(t)-6.5,0,1)))))/np.sqrt(S[d]),0),n)*(.5*(1+np.tanh((t-.45*dt)/.012))))   # whiten, then cut everything before 0.45 delay
            N=4*np.sum(abs(he[b])**2/S[d][b])/T; Y=np.fft.ifft(np.r_[np.where(b,4*X*np.conj(he)/np.sqrt(S[d]),0),np.zeros(n-len(f))]); j=np.round((8+dt*np.linspace(.94,1.06,121)-(i/4096+t0+8-tq))*4096).astype(int); r.append((A*np.sqrt(N),abs(Y[j])/np.sqrt(N)))
        if r: out.append(r)
    return out,dict(snr=np.sqrt(sum((v[0]*v[3])**2 for v in M.values())),dt=dt,a=a)
GA=np.linspace(0,.8,161)
def lnlik(r): L=0; 
def lnlik(r):
    L=0
    for rho,z in r: x=GA[:,None]*rho*z[None]; L=L+np.log(ive(0,x))+x-(GA[:,None]*rho)**2/2
    m=L.max(); return np.log(np.exp(L-m).mean(1))+m
def lim(L): p=np.exp(L-L.max()); c=np.cumsum(p); return float(np.interp(.9,c/c[-1],GA))
if __name__=='__main__':
    if sys.argv[1]=='rw':
        sys.path.insert(0,Hq+'code/first_opening'); import kerr_gamma as k
        for w in (.25,.37367,.45): print('w',w,'transmission: Regge-Wheeler %.6f, Teukolsky program %.6f'%(rw_gamma(w),1-k.refl(1e-9,w)))
        print('RESULT rw'); sys.exit()
    mode=sys.argv[1]; NT=int(os.environ.get('NT','24')); amp=float(os.environ.get('AMP','0')); LL=[]; 
    for nm in sys.argv[2:]:
        rg=np.random.default_rng(abs(hash(nm))%2**31 if False else sum(map(ord,nm))); cs=[0.] if mode=='on' else [float(v) for v in rg.choice(np.r_[np.arange(-200,-20,2.3),np.arange(20,200,2.3)],NT,replace=False)]
        o,i=run(nm,cs,inj=amp or None,rg=rg if mode=='off' else None); L=[lnlik(r) for r in o]; LL.append(L); r=o[0]; print('%-18s snr %.1f dt %.3f rho1 %.1f n %d | median limit alone %.3f'%(nm,i['snr'],i['dt'],np.sqrt(sum(x[0]**2 for x in r)),len(o),np.median([lim(l) for l in L])),flush=True)
    k=min(map(len,LL)); J=[lim(sum(L[j] for L in LL)) for j in range(k)]; q=np.percentile(J,[16,50,84]); print('RESULT program 2, %s, injected A=%.2f: joint limit(s) median %.3f (68%%: %.3f-%.3f), n=%d, share above injected %.2f'%(mode,amp,q[1],q[0],q[2],k,np.mean(np.array(J)>=amp)))
