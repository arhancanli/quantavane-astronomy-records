"""Program 1: the model claimed for GW190521, h = h_GR [1 + A e^{i phi} (R + R^2)], for any merger with public posterior samples.
 python hq_claim.py fit EVENT..          does the merger model fit (C3)? uses data up to 0.15 s after the merger
 python hq_claim.py noise EVENT..        likelihoods for stretches of real noise, without and with planted echoes -> out/EVENT_bg.npz
 python hq_claim.py open EVENT..         the stretch after the merger itself -> sealed/EVENT.npz (prints nothing about it except for GW190521)"""
import sys,os,json,numpy as np,lal,lalsimulation as ls
from scipy.special import i0e
D=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; EV=json.load(open(D+'data/events.json')); MT=lal.MTSUN_SI; FS=2048; T=8; n8=T*FS; f=np.arange(n8//2+1)/T; FLO=float(os.environ.get('FLO','20')); band=(f>=FLO)&(f<=900); J=int(os.environ.get('NJ','120')); NS=int(os.environ.get('NS','160')); AG=np.linspace(0,2,81); KL=np.arange(-13,13.01,.2); PL=np.array([0.3,.45,.6,.8,1.07,1.4,2.0]); PRE=2.0   # the window starts PRE s before the merger
SG=int(os.environ.get('SIGN','1')); UNIT=float(os.environ.get('UNIT','0.5'))   # 0.5: A as in the CODE of the claim (real part of a one-sided spectrum); 1: A as printed in its equations (3), (4)
PSDC=os.environ.get('PSDC','0')=='1'; CODE=os.environ.get('CODE','1')=='1'   # second echo turned against the first by exp(-2 pi i dt / T), T = length of the array in the claim's code (merger wave + 3 dt), because its frequency list starts one bin high
LWAVE=float(os.environ.get('LWAVE','0.3')); CUTM=os.environ.get('CUTM','0')=='1'                                                   # the claim's prior: both redshifted masses between 50 and 200 suns
def series(n):
    e=EV[n]; W={}; S={}; ok=None
    for d in e['det']:
        z=np.load(f'{D}strain/{n}_{d}.npz'); x=z['x']; t0=float(z['t0']); bad=~np.isfinite(x); x=np.where(bad,0,x); x=x-x.mean(); N=len(x); ha=np.hanning(16384); Q=[]
        for i in range(0,N-16383,8192):
            if abs(t0+(i+8192)/4096-e['gps'])<8 or bad[i:i+16384].any(): continue
            Q.append(abs(np.fft.rfft((x[i:i+16384]-x[i:i+16384].mean())*ha))**2)
        P=np.median(Q,0)/np.log(2)*2/(4096*(ha**2).sum())
        if PSDC: # the claim's data.ini: 8 s Hann pieces every 4 s over +-256 s, event included, mean of the medians of odd and even pieces
            hb=np.hanning(32768); q=[abs(np.fft.rfft((x[i:i+32768]-x[i:i+32768].mean())*hb))**2 for i in range(0,N-32767,16384) if not bad[i:i+32768].any()]; bias=lambda m:sum((-1)**(k+1)/k for k in range(1,m+1)); P8=.5*(np.median(q[::2],0)/bias(len(q[::2])|1)+np.median(q[1::2],0)/bias(len(q[1::2])|1))*2/(4096*(hb**2).sum()); P=P8[::2]
        F=np.arange(int(N/4096*1024)+1)/(N/4096); Sf=np.interp(F,np.arange(8193)/4.,P); ed=np.minimum(1,np.minimum(np.arange(N),np.arange(N)[::-1])/8192); X=np.fft.rfft(x*ed)[:len(F)]/4096; W[d]=np.fft.irfft(np.where((F>=FLO)&(F<=900),X/np.sqrt(Sf),0),int(N/4096*FS))*FS; S[d]=np.interp(f,np.arange(8193)/4.,P); g=np.ones(len(W[d]),bool)
        for u in np.unique(np.nonzero(bad)[0]//4096): g[max(0,(u-3)*FS):(u+4)*FS]=False
        ok=g if ok is None else ok&g
    return W,S,t0,ok
def samples(n,tag='x',j=J,seed=3):
    p=f'{D}post/{n}_{tag}.npz'; p=p if os.path.exists(p) else f'{D}post/{n}_s.npz'; z=np.load(p); g_=np.nonzero((z['mass_1']<=200)&(z['mass_2']>=50))[0] if CUTM else np.arange(len(z['mass_1'])); i=np.random.default_rng(seed).permutation(g_)[:j]; m=json.loads(str(z['meta'])); fr=[v for k,v in m.items() if k in('f_ref','reference-frequency','reference_frequency')]; import re; fr=float(re.findall(r'[\d.]+',fr[0])[0]) if fr and re.findall(r'[\d.]+',fr[0]) else 20.
    return {k:z[k][i] for k in z.files if z[k].ndim and len(z[k])==len(z['mass_1'])},fr,str(z['table'])
def wave(s,j,fr,dets,tab,tref): # spectra per detector, time zero = tref
    m1,m2=s['mass_1'][j]*lal.MSUN_SI,s['mass_2'][j]*lal.MSUN_SI; g=lambda k:float(s[k][j]) if k in s else 0.
    inc,a,b,c,p,q,r=ls.SimInspiralTransformPrecessingNewInitialConditions(g('theta_jn'),g('phi_jl'),g('tilt_1'),g('tilt_2'),g('phi_12'),g('a_1'),g('a_2'),m1,m2,fr,g('phase')); L=lal.CreateDict()
    if 'SpinTaylor' in tab: ls.SimInspiralWaveformParamsInsertPhenomXPrecVersion(L,320)
    try: hp,hc=ls.SimInspiralChooseFDWaveform(m1,m2,a,b,c,p,q,r,g('luminosity_distance')*1e6*lal.PC_SI,inc,g('phase'),0,0,0,1./T,min(FLO,20.),1024.,fr,L,ls.IMRPhenomXPHM)
    except RuntimeError: hp,hc=ls.SimInspiralChooseFDWaveform(m1,m2,a,b,c,p,q,r,g('luminosity_distance')*1e6*lal.PC_SI,inc,g('phase'),0,0,0,1./T,min(FLO,20.),1024.,fr,None,ls.IMRPhenomXPHM)
    hp,hc=(np.r_[u.data.data,np.zeros(len(f))][:len(f)] for u in (hp,hc)); tc=g('geocent_time'); G=lal.GreenwichMeanSiderealTime(lal.LIGOTimeGPS(tc)); o={}
    for d in dets: X=lal.cached_detector_by_prefix[d]; fp,fc=lal.ComputeDetAMResponse(X.response,g('ra'),g('dec'),g('psi'),G); dt=lal.TimeDelayFromEarthCenter(X.location,g('ra'),g('dec'),lal.LIGOTimeGPS(tc)); o[d]=(fp*hp+fc*hc)*np.exp(-2j*np.pi*f*(tc+dt-tref))
    return o
def refl(M,a): w=2*np.pi*f*M*MT; q=np.sqrt(1-a*a); r=1+q; return np.exp(-abs(w-a/r)/2/(q/r/4/np.pi))
def dly(M,a,k): return 4*M*MT*(1+(1-a*a)**-.5)*(np.log(M*1.98841e30/2.176434e-8)+np.log(10)*k)
taper=np.interp(np.arange(n8)/FS,[0,.4,T-.4,T],[0,1,1,0])
def cutout(W,t0,t): # whitened data from t-PRE to t-PRE+T as spectra
    i=int(round((t-PRE-t0)*FS)); return {d:np.fft.rfft(W[d][i:i+n8]*taper)/FS for d in W},t0+i/FS+PRE
class Echo: # templates of one posterior sample: first and second echo without delay
    def __init__(s,h,S,M,a):
        R=refl(M,a); s.e1={d:np.where(band,UNIT*h[d]*R/np.sqrt(S[d]),0) for d in h}; s.e2={d:np.where(band,UNIT*h[d]*R*R/np.sqrt(S[d]),0) for d in h}; s.N1=sum(4*np.sum(abs(v)**2)/T for v in s.e1.values()); s.N2=sum(4*np.sum(abs(v)**2)/T for v in s.e2.values()); s.tau=np.maximum(dly(M,a,KL),.03); s.i1=np.round(s.tau*FS).astype(int); s.i2=np.round(2*s.tau*FS).astype(int); c=np.fft.ifft(np.r_[4*sum(s.e1[d]*np.conj(s.e2[d]) for d in h),np.zeros(n8-len(f))])*FS; s.x=c[(-s.i1)%n8]   # <e1(t-tau)|e2(t-2tau)>
        s.ok=s.i2<int((T-PRE-.5)*FS); s.rel=SG*(np.exp(-2j*np.pi*s.tau/(LWAVE+3*s.tau)) if CODE else np.ones(len(s.tau))); s.N=s.N1+np.where(s.ok,s.N2+2*np.real(np.conj(s.rel)*s.x),0)
    def z(s,Y): # Y whitened spectra, time zero at the merger; returns |Z| on the grid of distances and the first-echo filter peak
        y1=np.fft.ifft(np.r_[4*sum(Y[d]*np.conj(s.e1[d]) for d in Y),np.zeros(n8-len(f))])*FS; y2=np.fft.ifft(np.r_[4*sum(Y[d]*np.conj(s.e2[d]) for d in Y),np.zeros(n8-len(f))])*FS; s.last=y1; return y1[s.i1]+np.conj(s.rel)*y2[np.minimum(s.i2,n8-1)]*np.where(s.ok,1,0)
    def L(s,Y): # likelihood ratio for every A (rows) and distance (columns), phase averaged
        z=abs(s.z(Y)); x=AG[:,None]*z[None]; e=np.log(i0e(x))+x-AG[:,None]**2*s.N[None]/2; return e
shift=np.exp(-2j*np.pi*f*PRE)
def lme(x,ax): m=x.max(ax,keepdims=True); return (m+np.log(np.mean(np.exp(x-m),ax,keepdims=True))).squeeze(ax)
if __name__=='__main__':
    mode=sys.argv[1]
    for o in ('out','sealed'): os.makedirs(D+o,exist_ok=True)
    for n in sys.argv[2:]:
        W,S,t0,ok=series(n); s,fr,tab=samples(n); tm=float(np.median(s['geocent_time'])); dets=list(W); H=[wave(s,j,fr,dets,tab,tm) for j in range(len(s['mass_1']))]; w=[{d:np.where(band,h[d]/np.sqrt(S[d]),0) for d in h} for h in H]
        if mode=='fit':
            Y,t1=cutout(W,t0,tm); g=np.fft.irfft; cut=np.arange(n8)/FS<PRE+.15; Y={d:np.fft.rfft(np.fft.irfft(Y[d],n8)*cut) for d in Y}; ph=np.exp(-2j*np.pi*f*(PRE+tm-t1)); r=[]
            for j in range(len(H)): a=sum(4*np.sum(Y[d]*np.conj(w[j][d]*ph))/T for d in Y); b=sum(4*np.sum(abs(w[j][d])**2)/T for d in Y); r.append((a.real/np.sqrt(b),np.sqrt(b),abs(a)/np.sqrt(b)))
            r=np.array(r); snr=float(np.median(s['network_matched_filter_snr'])) if 'network_matched_filter_snr' in s else np.nan; print('%-18s %-34s f_ref %g detectors %s | matched loudness of the samples %.1f (best %.1f), expected %.1f, file %.1f | spin %.2f mass %.0f'%(n,tab,fr,'+'.join(dets),np.median(r[:,0]),r[:,0].max(),np.median(r[:,1]),snr,np.median(s['final_spin']),np.median(s['final_mass'])),flush=True); continue
        E=[Echo(H[j],S,s['final_mass'][j],min(s['final_spin'][j],.98)) for j in range(len(H))]; ps=np.exp(-2j*np.pi*f*PRE)
        if mode=='noise':
            rg=np.random.default_rng(900+list(EV).index(n)); nt=len(W[dets[0]]); tt=t0+np.arange(nt)/FS; c=ok&(tt>t0+6)&(tt<tt[-1]-T-1)&~((tt>tm-12)&(tt<tm+12)); c=np.nonzero(c)[0]; LB=[]; PB=[]; pk=[]; tried=0; pp=[]
            while len(LB)<NS and tried<3*NS:
                t=t0+c[rg.integers(len(c))]/FS; Y,_=cutout(W,t0,t); Y={d:v*np.exp(2j*np.pi*f*PRE) for d,v in Y.items()}; tried+=1; q=E[0]; q.z(Y); u=abs(q.last[int(.3*FS):int(3.5*FS)]).max()/np.sqrt(q.N1)
                if u>=6: continue
                sub=rg.choice(len(H),min(40,len(H)),replace=False); LB.append(lme(np.stack([lme(E[j].L(Y),1) for j in sub]),0)); j0=rg.integers(len(H)); k0=rg.integers(len(KL)); phi=rg.uniform(0,2*np.pi); a=E[j0]; row=[]
                for A in PL:
                    Q={d:Y[d]+A*np.exp(1j*phi)*(a.e1[d]*np.exp(-2j*np.pi*f*a.tau[k0])+a.rel[k0]*a.e2[d]*np.exp(-4j*np.pi*f*a.tau[k0])) for d in Y}; row.append(lme(np.stack([lme(E[j].L(Q),1) for j in sub]),0))
                PB.append(row); pp.append((a.tau[k0],KL[k0]))
            np.savez(f'{D}out/{n}_bg{"" if SG>0 else "m"}.npz',L=np.array(LB,np.float32),P=np.array(PB,np.float32),tried=tried,rho=np.median([np.sqrt(e.N1) for e in E]),rho2=np.median([np.sqrt(e.N1+e.N2) for e in E]),pp=pp); B=np.exp(lme(np.array(LB),1)); print('%-18s noise stretches %d of %d tried | loudness of a full first echo %.1f, both %.1f | Bayes factor in noise: median %.2f, above 7.5: %.3f'%(n,len(LB),tried,np.median([np.sqrt(e.N1) for e in E]),np.median([np.sqrt(e.N1+e.N2) for e in E]),np.median(B),np.mean(B>7.5)),flush=True)
        if mode=='open':
            Y0,t1=cutout(W,t0,tm); ph=np.exp(2j*np.pi*f*(PRE+tm-t1)); LL=[]; pk=[]
            for j in range(len(H)): Y={d:Y0[d]*ph-w[j][d] for d in Y0}; e=E[j].L(Y); LL.append(e); pk.append(abs(E[j].last[int(.3*FS):int(3.5*FS)]).max()/np.sqrt(E[j].N1))
            LL=np.array(LL); np.savez(f'{D}sealed/{n}{"" if SG>0 else "m"}.npz',L=lme(lme(LL,2),0),L0=lme(LL[:,:,abs(KL).argmin()],0),peak=np.median(pk),K=lme(lme(LL,1),0),t=np.array([E[j].tau for j in range(len(H))]),LJK=lme(LL,1).astype(np.float32),LJA=lme(LL,2).astype(np.float32),rho=np.median([np.sqrt(e.N1) for e in E]))
            if n=='GW190521':
                L=lme(lme(LL,2),0); L0=lme(LL[:,:,abs(KL).argmin()],0); q=lambda l:(lambda c:[float(np.interp(p,c,AG)) for p in(.05,.5,.95)])(np.cumsum(np.exp(l-l.max()))/np.exp(l-l.max()).sum()); JK=lme(LL,1); p=np.exp(JK-JK.max()); tk=np.array([E[j].tau for j in range(len(H))]); i=np.argsort(tk.ravel()); c=np.cumsum(p.ravel()[i])/p.sum(); tq=[float(tk.ravel()[i][np.searchsorted(c,v)]) for v in (.05,.5,.95)]; pk_=p.sum(0); ck=np.cumsum(pk_)/pk_.sum(); print('GW190521, sign %+d, f_low %g, %d samples of %s: distance free: Bayes factor %.2f, A %.2f (%.2f-%.2f), first echo at %.3f s (%.3f-%.3f), log10 Lambda %.1f (%.1f-%.1f) | Planck length: Bayes factor %.2f, A %.2f (%.2f-%.2f) | loudness of a full first echo %.1f, both %.1f'%(SG,FLO,len(H),tab,np.exp(lme(L,0)),*[q(L)[k] for k in(1,0,2)],*[tq[k] for k in(1,0,2)],*[float(np.interp(v,ck,KL)) for v in(.5,.05,.95)],np.exp(lme(L0,0)),*[q(L0)[k] for k in(1,0,2)],np.median([np.sqrt(e.N1) for e in E]),np.median([np.sqrt(e.N1+e.N2) for e in E])),flush=True)
            else: print(n,'opened into sealed',flush=True)
    print('RESULT',mode,'done',len(sys.argv)-2)
