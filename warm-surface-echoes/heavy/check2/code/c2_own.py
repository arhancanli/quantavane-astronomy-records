"""Referee's own program. Merger: IMRPhenomTPHM (time domain) fitted to the data by maximum likelihood, from the LVK samples as start; subtracted; echo: the recipe of the claim's code line by line in the time domain (own port), ln Lambda from -30 to 30; size limit by own noise stretches.
python c2_own.py EVENT.."""
import os,sys,json,time,numpy as np,lal,lalsimulation as ls
from scipy.special import i0e
from scipy.optimize import minimize
D='../'; EV=json.load(open(D+'data/events.json')); FS=2048; T=8; N=T*FS; f=np.arange(N//2+1)/T; B=(f>=20)&(f<=600); nb=B.sum(); AG=np.linspace(0,2,81); PL=[.3,.45,.6,.8,1.07]; LA=np.arange(-30,30.01,.5); PRE=1.; ND=int(sys.argv[1]); NST=int(os.environ.get("NST","200")); MS=4.925490947e-6
def white(n):
    W={}; S={}
    for d in EV[n]['det']:
        z=np.load(D+f'strain/{n}_{d}.npz'); x=z['x']-z['x'].mean(); t0=float(z['t0']); L=4*4096; w=np.sin(np.pi*(np.arange(L)+.5)/L)**2; P=[]
        for i in range(0,len(x)-L+1,L//2):
            t=t0+i/4096
            if t+4>EV[n]['gps']-3 and t<EV[n]['gps']+6: continue
            P.append(abs(np.fft.rfft(x[i:i+L]*w))**2)
        P=np.array(P); m=lambda q:np.median(q,0)/np.log(2); P=.5*(m(P[::2])+m(P[1::2]))*2/(4096*np.sum(w*w)); F=np.fft.rfftfreq(len(x),1/4096); s=np.interp(F,np.arange(L//2+1)/4,P); e=np.clip(np.minimum(np.arange(len(x)),np.arange(len(x))[::-1])/4096,0,1); X=np.fft.rfft(x*e)/4096; X[(F<20)|(F>600)]=0; X/=np.sqrt(s); n2=int(len(x)/4096*FS); W[d]=np.fft.irfft(X[:n2//2+1],n2)*FS; S[d]=np.interp(f,np.arange(L//2+1)/4,P)
    return W,S,t0
win=np.interp(np.arange(N)/FS,[0,.3,T-.3,T],[0,1,1,0])
def cut(W,t0,t): i=int(round((t-PRE-t0)*FS)); return np.concatenate([(np.fft.rfft(W[d][i:i+N]*win)/FS)[B] for d in W]),t0+i/FS   # spectra from the start of the window
def td(p,s,fr,dets,tc0):  # p: m1 m2 a1 a2 t1 t2 phi12 phijl thjn psi phase dt ; returns detector series of unit distance and their start time (relative to tc0)
    m1,m2,a1,a2,t1,t2,p12,pjl,th,psi,ph,dt=p; inc,*sp=ls.SimInspiralTransformPrecessingNewInitialConditions(th,pjl,t1,t2,p12,a1,a2,m1*lal.MSUN_SI,m2*lal.MSUN_SI,fr,ph); hp,hc=ls.SimInspiralChooseTDWaveform(m1*lal.MSUN_SI,m2*lal.MSUN_SI,*sp,1e9*lal.PC_SI,inc,ph,0,0,0,1./FS,20.,fr,None,ls.IMRPhenomTPHM); G=lal.GreenwichMeanSiderealTime(lal.LIGOTimeGPS(s['tc'])); o={}; ep=float(hp.epoch)
    for d in dets: X=lal.cached_detector_by_prefix[d]; fp,fc=lal.ComputeDetAMResponse(X.response,s['ra'],s['dec'],psi,G); o[d]=(fp*hp.data.data+fc*hc.data.data,ep+s['tc']-tc0+dt+lal.TimeDelayFromEarthCenter(X.location,s['ra'],s['dec'],lal.LIGOTimeGPS(s['tc'])))
    return o
def spec(x,t): # series starting t seconds after the start of the window -> spectrum in the band
    k=int(np.floor(t*FS)); y=np.zeros(N); j=min(len(x),N-k); y[k:k+j]=x[:j]; return (np.fft.rfft(y)/FS*np.exp(-2j*np.pi*f*(t-k/FS)))[B]
def echo(x,M,a,la,ph=0.,ne=2): # own port of the claim's recipe: only the part after the merger wave
    q=x*x; i=np.nonzero(q>1e-8*q.max())[0]; i0,i1=i[0],i[-1]+1; b=np.sqrt(1-a*a); rp=M*(1+b); dl=4*MS*M*(1+b)/b*(np.log(M*1.989e30/2.17647e-8)+la); OH=a*M/(rp*rp+a*a*M*M)/MS; TH=np.sqrt(M*M-a*a*M*M)/(2*M*rp)/(2*np.pi*MS); n=i1-i0+int((ne+1)*dl*FS); y=np.zeros(n); y[:i1-i0]=x[i0:i1]; Om=2*np.pi*(np.arange(n)+1)*FS/n; g=np.exp(-abs(Om-2*OH)/2/TH-1j*Om*dl); e=np.fft.ifft(np.fft.fft(y)*sum(g**k for k in range(1,ne+1))); e[:i1-i0]=0; return e,i0,dl  # complex: real part of exp(i ph) e
def ip(a,b): return 4/T*(a@np.conj(b.T))
def lme(x,ax): m=x.max(ax,keepdims=True); return (m+np.log(np.mean(np.exp(x-m),ax,keepdims=True))).squeeze(ax)
def qv(l): c=np.cumsum(np.exp(l-l.max())); return [float(np.interp(v,c/c[-1],AG)) for v in (.05,.5,.95)]
def cls(Ts,t,q):
    P0=np.r_[0,PL]; c=np.array([(x<=t).mean() for x in Ts]); r=np.minimum.accumulate(c/max(c[0],1e-9)); i=np.nonzero(r<=q)[0]
    if not len(i): return 9.
    i=i[0]; lo=max(r[i],1e-7); return P0[i-1]+(P0[i]-P0[i-1])*(np.log(r[i-1])-np.log(q))/(np.log(r[i-1])-np.log(lo))
for n in sys.argv[2:]:
    tt=time.time(); W,S,t0=white(n); dets=list(W); z=np.load(D+f'post/{n}_s.npz'); g=lambda k:z[k]; J=json.loads(str(z['meta'])); fr=20.; lab=str(z['table'])
    tc=float(np.median(z['geocent_time'])); Yr,ts=cut(W,t0,tc); t_=np.arange(N)/FS; key=('mass_1','mass_2','a_1','a_2','tilt_1','tilt_2','phi_12','phi_jl','theta_jn','psi','phase'); sq=np.concatenate([np.sqrt(S[d])[B] for d in dets])
    gate=np.where(t_<PRE+.12,1,0); fit=lambda Y:np.concatenate([np.fft.rfft(np.fft.irfft(np.r_[np.zeros(int(20*T)),y,np.zeros(N//2+1-int(20*T)-nb)],N)*gate)[B] for y in np.split(Y,len(dets))]); Yg=fit(Yr)
    def val(p,s,full=False):
        if not(20<p[0]<400 and 20<p[1]<400 and 0<=p[2]<.99 and 0<=p[3]<.99): return 1e6
        try: o=td(p,s,fr,dets,ts)
        except Exception: return 1e6
        h=np.concatenate([spec(*o[d]) for d in dets])/sq; r=ip(Yg,h).real; v=ip(h,h).real; return (o,h,r/v,np.sqrt(v)) if full else -r*abs(r)/v/2
    rg=np.random.default_rng(int(os.environ.get("SEED","5"))); c=[]
    for j in rg.permutation(len(z['mass_1']))[:250]:
        s=dict(tc=float(z['geocent_time'][j]),ra=float(z['ra'][j]),dec=float(z['dec'][j])); p=np.array([float(z[k][j]) for k in key]+[0.]); c.append((val(p,s),j,s,p))
    c.sort(key=lambda u:u[0]); best=(9e9,)
    for v,j,s,p in c[:3]:
        m=minimize(val,p,(s,),method='Nelder-Mead',options=dict(maxfev=1500,initial_simplex=np.vstack([p]+[p+np.eye(12)[i]*[8,8,-.1,-.1,.2,.2,.3,.3,.2,.2,.3,.002][i] for i in range(12)]),xatol=1e-4,fatol=.01)); best=min(best,(m.fun,j,s,m.x),key=lambda u:u[0])
    o,h,amp,rh=val(best[3],best[2],True); amp=float(amp); R=Yr-amp*h; rr=np.array([np.fft.irfft(np.r_[np.zeros(160),y,np.zeros(N//2+1-160-nb)],N)*FS for y in np.split(R,len(dets))]); y0=np.array([np.fft.irfft(np.r_[np.zeros(160),y,np.zeros(N//2+1-160-nb)],N)*FS for y in np.split(Yr,len(dets))]); sg=np.sqrt(2*580/2*1.) # rms of whitened noise in this unit: sqrt(bandwidth)
    q_=lambda x,a,b:float(np.sum(x[:,int((PRE+a)*FS):int((PRE+b)*FS)]**2)/FS/ (580*(b-a)*len(dets))) # power per unit of noise = 1
    print('%-17s %s | fit TPHM: loudness %.1f (file %.1f, best sample %.1f) masses %.0f %.0f | power of the rest over noise: before -.1..0 s %.2f, 0..0.03 s %.2f, 0.03..0.07 s %.2f, 0.07..0.15 s %.2f, 0.3..4 s %.2f (merger itself 0..0.03: %.1f, 0.03..0.07: %.1f)'%(n,lab,np.sqrt(max(0,-2*best[0])),np.median(z['network_matched_filter_snr']),np.sqrt(max(0,-2*c[0][0])),best[3][0],best[3][1],q_(rr,-.1,0),q_(rr,0,.03),q_(rr,.03,.07),q_(rr,.07,.15),q_(rr,.3,4),q_(y0,0,.03),q_(y0,.03,.07)),flush=True)
    # noise stretches
    c=np.arange(int(4*FS),len(W[dets[0]])-int(9*FS),FS//8); t=t0+c/FS; c=c[(t<tc-12)|(t>tc+12)]; c=rg.choice(c,NST,replace=False); X=np.array([cut(W,t0,t0+k/FS)[0] for k in c]+[R,Yr]).astype(np.complex64)
    Mf,af=z['final_mass'],np.clip(z['final_spin'],0,.97); dr=rg.integers(len(Mf),size=ND)
    if os.environ.get('MA'): u=[float(v) for v in os.environ['MA'].split(',')]; r2=np.random.default_rng(9); Mf=r2.normal(u[0],u[1],4000); af=np.clip(r2.normal(u[2],u[3],4000),0,.97)
    LT=np.zeros((len(PL)+1,NST),float)-1e9; acc=[]; tp=[]; NN=[]; plant=[(rg.integers(ND),rg.integers(len(LA)),rg.uniform(0,2*np.pi)) for _ in range(NST)]; PS=np.zeros((NST,nb*len(dets)),np.complex64)
    def bank(M,a):
        E=[]; tau=[]
        for la in LA:
            v=[]
            for d in dets: x,t1=o[d]; e,i0,dl=echo(x,M,a,la); v.append((spec(e.real,t1+i0/FS),spec(e.imag,t1+i0/FS)))
            E.append([np.concatenate([u[0] for u in v]),-np.concatenate([u[1] for u in v])]); tau.append(dl)
        return (np.array(E)*amp/sq).astype(np.complex64),np.array(tau)  # la x 2 x freq ; cos and sin parts
    for j in range(ND):
        E,tau=bank(Mf[dr[j]],af[dr[j]])
        for i,(jj,k,ph) in enumerate(plant):
            if jj==j: PS[i]=np.cos(ph)*E[k,0]+np.sin(ph)*E[k,1]
    A=AG[:,None,None]; LL={}; tot=[]; on=[]; onp=[]; r1=[]
    for j in range(ND):
        E,tau=bank(Mf[dr[j]],af[dr[j]]); n1=(4/T)*np.sum(abs(E)**2,-1); Nn=n1.mean(1); XE=lambda Q:(4/T)*np.real(np.einsum('kqf,sf->ksq',np.conj(E),Q,optimize=True)); xn=XE(X); xp=XE(PS); r1.append((np.sqrt(np.median(Nn)),float(np.median(abs(n1[:,0]-n1[:,1])/n1.sum(1)))))
        def LA_(x): u=np.hypot(x[...,0],x[...,1]); return lambda a:np.log(i0e(a*u))+a*u-a*a*Nn[:,None]/2
        row=[lme(LA_(xn[:,:NST])(.8),0)]+[lme(LA_(xn[:,:NST]+q*xp)(.8),0) for q in PL]; tot.append(row)
        F=LA_(xn[:,NST:]); on.append(np.array([F(a) for a in AG])); tp.append(tau)
        m_=min(40,NST); F2=LA_(xn[:,NST:NST+1]+1.07*xp[:,:m_]); onp.append(np.array([lme(F2(a),0) for a in AG]))
    tot=lme(np.array(tot),0); on=np.array(on); onp=lme(np.array(onp),0); l=lme(lme(on[...,0],2),0); l0=lme(on[:,:,abs(LA).argmin(),0],0); raw=lme(lme(on[...,1],2),0); t08=l[32]; tau=np.array(tp); pk=lme(on[...,0],1); wt=np.exp(pk-pk.max()); i=np.argsort(tau.ravel()); cw=np.cumsum(wt.ravel()[i])/wt.sum(); tq=[float(tau.ravel()[i][np.searchsorted(cw,v)]) for v in(.05,.5,.95)]
    ps=[qv(onp[:,k])[1] for k in range(onp.shape[1])]; bf=lambda v:float(np.exp(lme(v,0)))
    print('%-17s full first+second echo loudness %.1f (phase halves differ %.3f) | rest after merger: Bayes factor %.2f, at the Planck length %.2f, size %.2f (%.2f-%.2f), first echo at %.2f s (%.2f-%.2f) | chance of noise %.3f, alone 95%% limit %.2f | merger NOT subtracted: Bayes factor %.2f | echo of 1.07 planted into the real stretch after the merger (40): fitted size median %.2f, chance of noise below 0.01 in %.2f, statistic above the real one in %.2f | %.0f s'%(n,np.median([u[0] for u in r1]),np.median([u[1] for u in r1]),bf(l),bf(l0),*[qv(l)[k] for k in(1,0,2)],*[tq[k] for k in(1,0,2)],(tot[0]>=t08).mean(),cls(tot,t08,.05),bf(raw),np.median(ps),np.mean([(tot[0]>=v).mean()<.01 for v in onp[32]]),np.mean(onp[32]>t08),time.time()-tt),flush=True)
    np.savez(f'data/own_{n}{os.environ.get("TAG","")}.npz',noise=tot,on=l,on0=l0,planted=onp,tau=tau,pk=pk,fit=best[3],amp=amp)
print('RESULT own',len(sys.argv)-2)
