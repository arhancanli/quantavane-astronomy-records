"""Limit on an echo from a surface at any distance from the horizon: program 1.
 python echo_map.py run [EVENT ..]     filter the data, likelihoods of 600 stretches of noise and (sealed) of the event, for every depth
 python echo_map.py sim N EVENT ..     relativity-only mergers in noise before the event; with SIMECHO=1 an echo of 0.3 is added in raw strain; SIMSTART: number of the first one
 then echo_map_sum.py marks | openFolders: ECHO_STRAIN (list of folders separated by :) holds NAME_H1.npz / NAME_L1.npz; all else lies in ../../ of this file."""
import sys,os,json,glob,numpy as np
from scipy.special import i0e
from scipy.interpolate import RegularGridInterpolator
R0=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; W=R0+'map/'; STR=os.environ.get('ECHO_STRAIN',R0+'data/strain').split(':')
MT=4.925490947641267e-6; FS=2048; NB=600; NV=16; KG=np.arange(-13,35.01,.5); EV=json.load(open(R0+'data/ev.json')); z_=np.load(R0+'data/kerr_R2.npz'); R2=RegularGridInterpolator((z_['A'],z_['W']),z_['R2'],bounds_error=False,fill_value=None)
FAM=('int+','int-','ext+','R','p0+','p10+'); UNIT={'int+':1,'int-':1,'ext+':12.,'R':.5,'p0+':1,'p10+':2.}; AG=np.array([0,.03,.05,.07,.09,.11,.14,.18,.24,.35]); AF=np.linspace(0,.6,61); IREF=.1   # sizes = AG x UNIT
def depths(fam): return [('k',k) for k in KG]+([('fl15',0),('free',0)] if fam in('int+','int-') else []) if fam in FAM[:4] else [('k',0.)]
def wave(m1,m2,chi,f):
    import lal,lalsimulation as ls
    hp,_=ls.SimInspiralChooseFDWaveform(m1*lal.MSUN_SI,m2*lal.MSUN_SI,0,0,chi,0,0,chi,1e9*lal.PC_SI,0,0,0,0,0,f[1],20.,1024.,20.,None,ls.IMRPhenomXAS); h=np.zeros(len(f),complex); d=hp.data.data; n=min(len(d),len(h)); h[:n]=d[:n]; return h
def g_(a): return 4*(1+(1-a*a)**-.5)
def delay(a,M,k): return g_(a)*M*MT*(np.log(1.8*M*1.98841e30/2.176434e-8)-np.log(10)*k)
def kernel(fam,a,M,f):
    w=2*np.pi*f*M*MT; a=min(max(a,.4),.92); r2=np.where(w<.06,1.,np.where(w>1.1,0.,np.maximum(R2(np.c_[np.full(len(w),a),np.clip(w,.06,1.1)]),0))); RB=np.sqrt(r2)
    if fam=='copy': return np.ones(len(f))
    if fam=='R': return RB
    s=np.sqrt(1-a*a); rp=1+s; TH=s/rp/4/np.pi; q=w-a/rp; X=np.exp(-abs(q)/2/TH)*np.exp((-1j if fam[-1]=='-' else 1j)*q/np.pi/TH*np.log(np.maximum(abs(q),1e-12))); return np.where(w<1,(1-r2)/np.maximum(RB,1e-4),0)*X if fam=='ext+' else RB*X
def trunc(h,f,M,t0): # wave after t0 (in M from the peak), smooth edge
    n=2*(len(f)-1); T=1/f[1]; u=h*np.exp(-1j*np.pi*f*T); x=np.fft.irfft(u)*n; env=abs(np.fft.ifft(np.r_[u,np.zeros(n-len(u))])); t=np.arange(n)*T/n-T/2; m=M*MT; return np.fft.rfft(x*.5*(1+np.tanh((t-t[np.argmax(env)]-t0*m)/(2.5*m))))/n*np.exp(1j*np.pi*f*T)
def base(fam,h,f,M): return trunc(h,f,M,{'R':-10.,'copy':-10.,'p0+':0.,'p10+':10.}[fam]) if fam in('R','copy','p0+','p10+') else h
def strain(n):
    o={}
    for d in ('H1','L1'):
        for b in STR:
            p=f'{b}/{n}_{d}.npz'
            if os.path.exists(p): z=np.load(p); o[d]=(z['x'],float(z['t0'])); break
    return o
def post(n):
    p=W+f'post/{n}.npz'
    if os.path.exists(p): z=np.load(p); return dict(M=z['final_mass'],a=np.clip(z['final_spin'],.05,.95),m1=float(np.median(z['mass_1'])),m2=float(np.median(z['mass_2'])),chi=float(np.median(z['chi_eff'])),src='samples')
    e=EV[n]; z=1+e['redshift'][0]; r=np.random.default_rng(1); m1,m2=e['mass_1_source'][0]*z,e['mass_2_source'][0]*z; c=e['chi_eff'][0]; s=lambda t:max(map(abs,t[1:]))/1.645; et=m1*m2/(m1+m2)**2; a=c*(1-.129*c*et-.384*et*et-2.686*et)+2*3**.5*et-3.454*et*et+2.353*et**3
    return dict(M=z*(e['final_mass_source'][0]+s(e['final_mass_source'])*r.normal(size=2100)),a=np.clip(a+np.hypot(.6*s(e['chi_eff']),.02)*r.normal(size=2100),.05,.95),m1=m1,m2=m2,chi=c,src='table')
def lnL(q,p,x): # q=|z| (rows x times), p=prior over time, x=size*loudness
    y=(x*q).astype(np.float32); e=np.log(i0e(y))+y-x*x/2; m=e.max(1,keepdims=True); return np.log((np.exp(e-m)*p).sum(1))+m[:,0]
def run(name,sim=None):
    rng=np.random.default_rng(4000+list(EV).index(name)+(0 if sim is None else 1000*(1+sim['k']))); D=strain(name); P=post(name); gps=EV[name]['gps']; mf,af=float(np.median(P['M'])),float(np.median(P['a'])); m1,m2,chi=P['m1'],P['m2'],P['chi']; info={}
    if sim is not None: # add a merger (and an echo) with slightly other masses to the noise before the event
        C0=json.load(open(W+f'out/{name}.json')); D2={}; i=sim['rng'].integers(len(P['M'])); ph=sim['rng'].uniform(0,2*np.pi); s1=1+.01*sim['rng'].normal(); c1=.05*sim['rng'].normal(); t_=min(t for _,t in D.values()); gps2=t_+30+(gps-t_-65)*sim['rng'].random()
        for d,(x,t0) in D.items():
            n=int((gps-10-t0)*4096)//8192*8192; x=x[:n].copy(); T=n/4096; f=np.arange(int(T*1024)+1)/T; h=wave(m1*s1,m2*s1,chi+c1,f); c=complex(*C0['C'][d]); H=h.copy()
            if sim['A']: H=H+sim['A']*np.exp(1j*ph)*h*kernel('int+',P['a'][i],P['M'][i],f)*np.exp(-2j*np.pi*f*delay(P['a'][i],P['M'][i],sim['depth']))
            Z=np.zeros(n//2+1,complex); Z[:len(f)]=c*H*np.exp(-2j*np.pi*f*(gps2+C0['off'][d]-t0)); D2[d]=(x+np.fft.irfft(Z,n)*4096,t0)
        D=D2; gps=gps2
    w={}; S={}; ok=None; n4=16384; ha=np.hanning(n4)
    for d,(x,t0) in D.items():
        bad=~np.isfinite(x); x=np.where(bad,0,x); x=x-x.mean(); N=len(x); Q=[]
        for i in range(0,N-n4+1,n4//2):
            if abs(t0+(i+n4/2)/4096-gps)<8 or bad[i:i+n4].any(): continue
            s=x[i:i+n4]; Q.append(abs(np.fft.rfft((s-s.mean())*ha))**2)
        if len(Q)<20: continue
        S[d]=np.median(Q,0)/np.log(2)*2/(4096*(ha**2).sum()); T=N/4096; edge=np.minimum(1,np.minimum(np.arange(N),np.arange(N)[::-1])/8192); f=np.arange(int(T*1024)+1)/T; w[d]=(np.fft.rfft(x*edge)[:len(f)]/4096,t0,T); g=np.ones(int(T*FS),bool)
        for u in np.unique(np.nonzero(bad)[0]//4096): g[max(0,int((u-3)*FS)):int((u+4)*FS)]=False
        ok=g if ok is None else ok&g
    t0=list(w.values())[0][1]; T=list(w.values())[0][2]; assert all(v[1]==t0 and v[2]==T for v in w.values()); n=int(T*FS); f=np.arange(n//2+1)/T; band=(f>=20)&(f<=900); fq=np.arange(n4//2+1)/4.; Sf={d:np.interp(f,fq,S[d]) for d in S}; Y={d:np.where(band,w[d][0]/np.sqrt(Sf[d]),0) for d in w}
    g8=np.arange(8*FS//2+1)/8.; b8=(g8>=20)&(g8<=900); S8={d:np.interp(g8,fq,S[d]) for d in S}; i0=int(round((gps-t0-6)*FS)); cut=np.arange(8*FS)<int(6.12*FS); w8={}
    for d in Y: x=np.fft.irfft(Y[d],n)*FS; w8[d]=np.fft.rfft(x[i0:i0+8*FS]*cut)/FS
    def fit(h):
        tot=0; o={}
        for d in Y:
            u=np.where(b8,h/np.sqrt(S8[d]),0); N=4*np.sum(abs(u)**2)/8; y=np.fft.ifft(np.r_[4*w8[d]*np.conj(u),np.zeros(8*FS-len(u))])*FS; j=np.arange(int(5.8*FS),int(6.12*FS)); k=j[np.argmax(abs(y[j]))]; o[d]=(y[k]/N,k/FS-6+gps); tot+=abs(y[k])**2/N
        return tot,o
    b=max(((fit(wave(m1*s,m2*s,np.clip(chi+c,-.8,.8),g8))[0],s,c) for s in (.94,.97,1,1.03,1.06) for c in (-.2,-.1,0,.1,.2)),key=lambda v:v[0]); m1*=b[1]; m2*=b[1]; chi=float(np.clip(chi+b[2],-.8,.8)); tot,o=fit(wave(m1,m2,chi,g8)); h=wave(m1,m2,chi,f); h8=wave(m1,m2,chi,g8); C={d:v[0] for d,v in o.items()}; td={d:v[1] for d,v in o.items()}; ref=float(np.mean(list(td.values())))
    for d in Y: Y[d]=Y[d]-C[d]*np.where(band,h/np.sqrt(Sf[d]),0)*np.exp(-2j*np.pi*f*(td[d]-t0))
    dmax=float(np.percentile(delay(P['a'],P['M'],-13.),99.9))*1.02; Lw=int(dmax*FS)+40; vi=rng.integers(len(P['M']),size=NV); var=[(P['a'][i],P['M'][i]) for i in vi]
    y={}; rho={}; V={}; LM=int(.25*FS)
    for fam in FAM+('copy',):
        K=kernel(fam,af,mf,f); bs=base(fam,h,f,m1+m2); q=0; r=0
        for d in Y: u=np.where(band,bs*K/np.sqrt(Sf[d]),0); r+=abs(C[d])**2*4*np.sum(abs(u)**2)/T; q=q+np.conj(C[d])*4*Y[d]*np.conj(u)*np.exp(2j*np.pi*f*(td[d]-ref))
        r=float(np.sqrt(r)); y[fam]=(np.fft.ifft(np.r_[q,np.zeros(n-len(f))])*FS/r).astype(np.complex64); rho[fam]=r
        if fam!='copy':
            K0=kernel(fam,af,mf,g8); b_=base(fam,h8,g8,m1+m2); V[fam]=[]
            for a_,M_ in var: c_=sum(abs(C[d])**2*4*np.where(b8,abs(b_)**2*kernel(fam,a_,M_,g8)*np.conj(K0)/S8[d],0) for d in Y); cc=np.fft.ifft(np.r_[c_,np.zeros(8*FS-len(c_))])*FS/r; V[fam].append(np.r_[cc[-LM:],cc[:LM+1]])
            V[fam]=np.pad(np.array(V[fam]),((0,0),(1,1))).astype(np.complex64)
    ts=np.arange(n)/FS; lim=ok&(ts>6)&(ts<T-dmax-4)&~((ts>gps-t0-8-dmax)&(ts<gps-t0+8)); cand=np.nonzero(lim)[0]; lo=int(.03*FS); cs=[]; tried=0
    while len(cs)<NB and tried<6*NB: j=int(rng.choice(cand)); tried+=1; cs+=[j] if abs(y['copy'][j+lo:j+Lw]).max()<6 else []
    good=len(cs)/tried; assert len(cs)==NB,'too many noise bursts'; cs=np.array(cs); on=int(round((ref-t0)*FS)); pk=float(abs(y['copy'][on+lo:on+Lw]).max()); scat=float(np.std(np.real(y['int+'][cs[:,None]+np.arange(lo,Lw,7)])))
    phs=np.exp(2j*np.pi*rng.random(NB)).astype(np.complex64); vr=rng.integers(NV,size=NB); kr=rng.uniform(-13,13,NB); sv={}; bg={}; dvar=lambda k:np.array([delay(a_,M_,k) for a_,M_ in var])
    for fam in FAM:
        LB=[]; LO=[]; 
        for kind,k in depths(fam):
            dl=delay(P['a'],P['M'],k) if kind!='free' else delay(P['a'],P['M'],np.random.default_rng(8).uniform(-13,13,len(P['M'])))
            if kind=='fl15': c=delay(af,mf,0); j0,j1=int(.85*c*FS),int(1.17*c*FS)+1; p=np.ones((j1-j0)//2+1)
            else:
                q=np.percentile(dl,[.2,99.8]); j0,j1=int(q[0]*FS)-4,int(q[1]*FS)+5; p=np.histogram(dl*FS,bins=np.arange(j0-1,j1+2,2))[0].astype(float); p=np.convolve(np.pad(p,2,mode='edge'),[.1,.25,.3,.25,.1],'valid')
            j=np.arange(len(p))*2+j0; p=(p/p.sum()).astype(np.float32); u=UNIT[fam]; zb=y[fam][cs[:,None]+j]; zo=y[fam][on+j][None]; LO.append(np.array([lnL(np.abs(zo),p,x*u*rho[fam])[0] for x in np.r_[IREF,AF]]))
            row=[lnL(np.abs(zb),p,IREF*u*rho[fam])]
            if sim is None:
                dd=np.array([delay(var[v][0],var[v][1],kk) for v,kk in zip(vr,kr)]) if kind=='free' else dvar(k)[vr]
                lag=np.clip(j[None]-np.round(dd*FS).astype(int)[:,None],-LM-1,LM+1)+LM+1; s_=V[fam][vr[:,None],lag]*phs[:,None]
                row+=[lnL(np.abs(zb+x*u*s_),p,IREF*u*rho[fam]) for x in AG[1:]]
            LB.append(np.array(row,np.float32))
        bg[fam]=np.array(LB); sv[fam]=np.array(LO)
    J=dict(name=name,dets=list(Y),snr=float(np.sqrt(tot)),C={d:[C[d].real,C[d].imag] for d in C},off={d:td[d]-ref for d in td},lag_ms=(td['H1']-td['L1'])*1e3 if len(Y)==2 else None,rho=rho,a=af,M=mf,dt_planck=float(delay(af,mf,0)),spread=float(np.std(delay(P['a'],P['M'],0))/delay(af,mf,0)),good=good,scatter=scat,src=P['src'],copy_peak=pk)
    if sim is None: np.savez(W+f'out/{name}.npz',**bg); np.savez(W+f'sealed/{name}.npz',peak=pk,trace_p=y['int+'][on+lo:on+Lw],trace_m=y['int-'][on+lo:on+Lw],trace_t0=lo/FS,**sv); J.pop('copy_peak'); json.dump(J,open(W+f'out/{name}.json','w')); print('%-18s %-5s snr %.1f lag %s a %.3f M %.1f (%s) echo time %.3f s +-%.1f%% loudness of a full echo %.1f outside %.2f flat %.1f after peak %.1f after +10 M %.1f | noise ok %.2f scatter %.2f'%(name,'+'.join(Y),J['snr'],'%.1f'%J['lag_ms'] if J['lag_ms'] else '-',af,mf,P['src'],J['dt_planck'],100*J['spread'],rho['int+'],rho['ext+'],rho['R'],rho['p0+'],rho['p10+'],good,scat),flush=True)
    else: np.savez(W+f"sim/{name}_{sim['k']}_{'e' if sim['A'] else 'g'}.npz",depth=sim['depth'],A=sim['A'],peak=pk,**{'bg_'+k:v[:,0] for k,v in bg.items()},**{'on_'+k:v for k,v in sv.items()})
if __name__=='__main__':
    m=sys.argv[1]
    for d in ('out','sealed','sim','logs'): os.makedirs(W+d,exist_ok=True)
    if m=='run':
        bad=0
        for nm in sys.argv[2:] or list(EV):
            if os.path.exists(W+f'out/{nm}.json') and len(sys.argv)<3: continue
            try: run(nm)
            except Exception as x: bad+=1; print(nm,'FAIL',type(x).__name__,str(x)[:150],flush=True)
        print('RESULT events',len(glob.glob(W+'out/*.json')),'of',len(EV),'failed',bad)
    if m=='sim':
        c=0; e=int(os.environ.get('SIMECHO','0')); st=int(os.environ.get('SIMSTART','0')); r=np.random.default_rng(500+e+1000*st); DP=[-13,0,13,25,35]
        for nm in sys.argv[3:]:
            for k in range(st,st+int(sys.argv[2])):
                try: run(nm,dict(k=k,A=.3 if e else 0,depth=DP[k%5],rng=r)); c+=1
                except Exception as x: print(nm,k,'FAIL',type(x).__name__,str(x)[:150],flush=True)
        print('RESULT simulated mergers',c,'with echo' if e else 'relativity only')
