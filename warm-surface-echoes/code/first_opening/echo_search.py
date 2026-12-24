# Echo search, program 1. steps: prep NAME.. | tests | open.  Post-merger data go to data/sealed and are read only by 'open'.
import sys,os,json,numpy as np, lal, lalsimulation as ls
from scipy.interpolate import RegularGridInterpolator
from scipy.special import i0e
H=E=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; MT=4.925490947641267e-6; EV=json.load(open(E+'data/ev.json')); FS=2048; NB=int(os.environ.get('NB','1200')); NV=16
z_=np.load(E+'data/kerr_R2.npz'); R2=RegularGridInterpolator((z_['A'],z_['W']),z_['R2'],bounds_error=False,fill_value=None)
FAM=('int+','int-','ext+','R','copy')
def wave(m1,m2,chi,f): # XAS spectrum on the uniform grid f
    df=f[1]; hp,_=ls.SimInspiralChooseFDWaveform(m1*lal.MSUN_SI,m2*lal.MSUN_SI,0,0,chi,0,0,chi,1e9*lal.PC_SI,0,0,0,0,0,df,20.,1024.,20.,None,ls.IMRPhenomXAS)
    h=np.zeros(len(f),complex); d=hp.data.data; n=min(len(d),len(h)); h[:n]=d[:n]; return h
def remnant(m1,m2,chi): # Rezzolla fit (equal aligned spins), mass left over
    q=m2/m1; e=q/(1+q)**2; a=chi*(1-.129*chi*e-.384*e*e-2.686*e)+2*3**.5*e-3.454*e*e+2.353*e**3; a=min(max(a,.42),.9); return a,(m1+m2)*(1-.0572*(4*e)**2-.03*chi*(4*e)**2)
def delay(a,Mf): return 4*Mf*MT*(1+(1-a*a)**-.5)*np.log(1.8*Mf*1.989e30/2.176e-8)
def kernel(fam,a,Mf,f):
    w=2*np.pi*f*Mf*MT; r2=np.where(w<.06,1.,np.where(w>1.1,0.,np.maximum(R2(np.c_[np.full(len(w),a),np.clip(w,.06,1.1)]),0))); RB=np.sqrt(np.abs(r2)); G=1-r2
    if fam in('copy',): return np.ones(len(f))
    if fam=='R': return RB
    s=np.sqrt(1-a*a); rp=1+s; OH=a/2/rp; TH=s/rp/4/np.pi; k=w-2*OH; W=np.exp(-abs(k)/2/TH)*np.exp((-1j if fam[-1]=='-' else 1j)*k/np.pi/TH*np.log(np.maximum(abs(k),1e-12)))
    return RB*W if fam[:3]=='int' else np.where(w<1,G/np.maximum(RB,1e-4),0)*W
def trunc(h,f,M,t0=-10.): # keep the part after t0 (units of M before the peak), smooth edge
    n=2*(len(f)-1); T=1/f[1]; ht=np.fft.irfft(h*np.exp(-2j*np.pi*f*T/2))*n; t=np.arange(n)*T/n-T/2; pk=t[np.argmax(abs(ht))]; m=M*MT
    return np.fft.rfft(ht*.5*(1+np.tanh((t-pk-t0*m)/(2.5*m))))/n*np.exp(2j*np.pi*f*T/2)
def load(name):
    out={}
    for d in ('H1','L1'):
        for b in (E+'data/strain/',E+'data/strain/'):
            p=f'{b}{name}_{d}.npz'
            if os.path.exists(p): z=np.load(p); out[d]=(z['x'],float(z['t0'])); break
    return out
def fake(D,e,m1,m2,chi,sim): # relativity-only merger (slightly different masses) added to real noise recorded before the event
    o={}; P=np.load(E+'data/prep/%s.npz'%sim['name']); 
    for d,(x,t0) in D.items():
        n=int((e['gps']-10-t0)*4096)//8192*8192; x=x[:n].copy(); N=len(x); T=N/4096; f=np.arange(int(T*1024)+1)/T; r=sim['rng']; h=wave(m1*sim['s'],m2*sim['s'],chi+sim['c'],f); C=P['C_'+d]
        H=np.zeros(N//2+1,complex); H[:len(f)]=C*h*np.exp(-2j*np.pi*f*(sim['gps']+float(P['off_'+d])-t0)); o[d]=(x+np.fft.irfft(H,N)*4096,t0)
    return o
def prep(name,rng,sim=None):
    e=EV[name]; gps=e['gps']; z1=1+e['redshift'][0]; m1=e['mass_1_source'][0]*z1; m2=e['mass_2_source'][0]*z1; chi0=e['chi_eff'][0]; D=load(name); D=D if sim is None else fake(D,e,m1,m2,chi0,sim); gps=gps if sim is None else sim['gps']; W={}; iS={}; ok=None; nfs=4096
    n4=4*nfs; ha=np.hanning(n4)
    for d,(x,t0) in D.items():
        bad=~np.isfinite(x); x=np.where(bad,0,x); x=x-x.mean(); N=len(x); P=[]
        for i in range(0,N-n4+1,n4//2):
            c=t0+(i+n4/2)/nfs
            if abs(c-gps)<8 or bad[i:i+n4].any(): continue
            s=x[i:i+n4]; P.append(abs(np.fft.rfft((s-s.mean())*ha))**2)
        if len(P)<20: continue
        P=np.median(P,0)/np.log(2)*2/(nfs*(ha**2).sum()); T=N/nfs; f=np.arange(int(T*1024)+1)/T; S=np.interp(f,np.arange(len(P))/4.,P); band=(f>=20)&(f<=900)
        edge=np.minimum(1,np.minimum(np.arange(N),np.arange(N)[::-1])/(2*nfs)); X=np.fft.rfft(x*edge)[:len(f)]/nfs; w=np.fft.irfft(np.where(band,X/np.sqrt(S),0),int(T*FS))*FS   # whitened: 4*Re int |X|^2/S
        iS[d]=P; W[d]=(w,t0,T); good=np.ones(int(T*FS),bool); b=np.nonzero(bad)[0]
        if len(b):
            for u in np.unique(b//nfs): good[max(0,int((u-3)*FS)):int((u+4)*FS)]=False
        ok=good if ok is None else ok&good
    T=min(v[2] for v in W.values()); t0=list(W.values())[0][1]; assert all(v[1]==t0 and v[2]==T for v in W.values()),'time stamps differ'; n=int(T*FS); f=np.arange(n//2+1)/T
    Sf={d:np.interp(f,np.arange(len(P))/4.,P) for d,P in iS.items()}; band=(f>=20)&(f<=900)
    # primary: only whitened data from -6 s to +0.12 s around the catalogue time are used
    g8=np.arange(8*FS//2+1)/8.; S8={d:np.interp(g8,np.arange(len(P))/4.,P) for d,P in iS.items()}; b8=(g8>=20)&(g8<=900); i0=int(round((gps-t0-6)*FS)); cut=np.arange(8*FS)<int(6.12*FS); w8={d:np.fft.rfft(W[d][0][i0:i0+8*FS]*cut)/FS for d in W}
    def fit(h,full=False):
        tot=0; o={}
        for d in W:
            a=np.where(b8,h/np.sqrt(S8[d]),0); N=4*np.sum(abs(a)**2)/8; Y=np.fft.ifft(np.r_[4*w8[d]*np.conj(a),np.zeros(8*FS-len(a))])*FS; j=np.arange(int(5.8*FS),int(6.12*FS)); k=j[np.argmax(abs(Y[j]))]; o[d]=(Y[k]/N,k/FS-6+gps); tot+=abs(Y[k])**2/N
        return (tot,o)
    best=max(((fit(wave(m1*s,m2*s,min(max(chi0+c,-.8),.8),g8))[0],s,c) for s in (.94,.97,1,1.03,1.06) for c in (-.2,-.1,0,.1,.2)),key=lambda v:v[0]); _,s,c=best; m1*=s; m2*=s; chi=min(max(chi0+c,-.8),.8); h=wave(m1,m2,chi,f); tot,o=fit(wave(m1,m2,chi,g8))
    a,Mf=remnant(e['mass_1_source'][0]*z1,e['mass_2_source'][0]*z1,chi0); Mf=e['final_mass_source'][0]*z1; C={d:v[0] for d,v in o.items()}; td={d:v[1] for d,v in o.items()}; ref=np.mean(list(td.values()))
    sM=max(abs(e['final_mass_source'][1]),abs(e['final_mass_source'][2]))/1.645/e['final_mass_source'][0]; sa=np.hypot(.6*max(abs(e['chi_eff'][1]),abs(e['chi_eff'][2]))/1.645,.01 if 'GW250114' in name else .02); dt0=delay(a,Mf); q=(1-a*a)**.5
    st=np.sqrt(sM**2+(a*sa/q**3/(1+1/q))**2+.01**2); half=int(np.ceil(2*st*dt0*FS)); tau=np.arange(-half,half+1)/FS; ptau=np.exp(-.5*(tau/dt0/st)**2); ptau/=ptau.sum()
    # take the fitted merger out, then filter
    for d in W:
        w,_,_=W[d]; hw=np.where(band,h/np.sqrt(Sf[d]),0)*np.exp(-2j*np.pi*f*(td[d]-t0)); W[d]=(np.fft.rfft(w)/FS-C[d]*hw,)
    hm=trunc(h,f,m1+m2); base={'int+':h,'int-':h,'ext+':h,'R':hm,'copy':hm}
    ts=(np.arange(n)/FS); lim=ok&(ts>6)&(ts<T-14)&~((ts>gps-t0-8-6)&(ts<gps-t0+8)); cand=np.nonzero(lim)[0]; tb=rng.choice(cand,NB)/FS+t0   # fake merger times
    B={}; Z={}; V={}; rho={}; hv8=wave(m1,m2,chi,g8); hm8=trunc(hv8,g8,m1+m2); r2=np.random.default_rng(5); var=[(max(min(a+sa*r2.normal(),.9),.42),Mf*(1+sM*r2.normal()),1+.01*r2.normal()) for _ in range(NV)]; dv=np.array([delay(x,y)*u-dt0 for x,y,u in var])
    adT=None
    for fam in FAM:
        K=kernel(fam,a,Mf,f); y=0; r=0
        for d in W:
            t_=np.where(band,base[fam]*K/np.sqrt(Sf[d]),0); r+=abs(C[d])**2*4*np.sum(abs(t_)**2)/T; y=y+np.conj(C[d])*np.fft.ifft(np.r_[4*W[d][0]*np.conj(t_)*np.exp(2j*np.pi*f*(td[d]-ref)),np.zeros(n-len(f))])*FS
        y=y/np.sqrt(r); rho[fam]=float(np.sqrt(r))
        ix=lambda t:np.round((np.asarray(t)-t0)*FS).astype(int)
        B[fam]=y[ix(tb+dt0)[:,None]+np.arange(-half,half+1)].astype(np.complex64); Z[fam]=y[ix(ref+dt0)+np.arange(-half,half+1)].astype(np.complex64)
        L=2*half+1; vv=np.zeros((NV,L),complex); K0=kernel(fam,a,Mf,g8); b_={'R':hm8,'copy':hm8}.get(fam,hv8)
        for i,(x,yM,u) in enumerate(var):
            Kv=kernel(fam,x,yM,g8); c_=0
            for d in W: c_=c_+abs(C[d])**2*4*np.where(b8,b_*b_.conj()*Kv*np.conj(K0)/S8[d],0)
            cc=np.fft.ifft(np.r_[c_,np.zeros(8*FS-len(c_))])*FS/rho[fam]; vv[i]=cc[np.round((tau-dv[i])*FS).astype(int)%(8*FS)]
        V[fam]=vv
        if fam=='copy': # 2016 train: 10 echoes, decay .9, alternating sign, spacing scanned, first echo within 1% of the spacing
            sp=np.arange(-half,half+1); nn=np.arange(10); g=(-.9*np.ones(10))**nn; off=np.linspace(-.01,.01,7)
            def train(tt): 
                j=ix(tt)[:,None,None,None]+np.round((dt0+sp[None,:,None,None]/FS)*FS*(nn+1+off[None,None,:,None])).astype(int); return (y[j]*g).sum(-1).reshape(len(tt),-1)/np.sqrt((g*g).sum())
            nb=min(NB,400); B['ada']=np.concatenate([train(tb[i:i+20]) for i in range(0,nb,20)]).astype(np.complex64)[:,::1]; Z['ada']=train(np.array([ref]))[0].astype(np.complex64); rho['ada']=rho['copy']*float(np.sqrt((g*g).sum()))
        if fam=='R':
            long=np.arange(0,int(1.3*dt0*FS)); B['deep']=y[ix(tb)[:,None]+long[::2]][:300].astype(np.complex64); Z['deep']=y[ix(ref)+long[::2]].astype(np.complex64)
    # template-free: aligned H1 x L1 power in 20 ms, 30-450 Hz, 0.05 s to 1.25 x delay after the merger
    if len(W)==2:
        bb=(f>30)&(f<450); an=[np.fft.ifft(np.r_[np.where(bb,W[d][0],0)*np.exp(2j*np.pi*f*(td[d]-ref)),np.zeros(n-len(f))])*FS*2*np.conj(C[d])/abs(C[d]) for d in ('H1','L1')]; x=np.real(an[0]*np.conj(an[1])); kk=int(.02*FS); x=np.convolve(x,np.ones(kk)/kk,'same'); x=x/np.std(x[lim]); u=np.arange(int(.05*FS),int(1.25*dt0*FS)); B['free']=np.array([x[ix(t)+u].max() for t in tb]); Z['free']=np.array([x[ix(ref)+u].max()])
    np.savez(E+(f'data/prep/{name}.npz' if sim is None else 'data/sim/%s_%d.npz'%(name,sim['k'])),rho=json.dumps(rho),dt0=dt0,st=st,a=a,Mf=Mf,ptau=ptau,snr=np.sqrt(tot),lag=(td.get('H1',0)-td['L1'])*1e3 if len(W)==2 else 0,dets='+'.join(W),dv=dv,**{'C_'+d:C[d] for d in C},**{'off_'+d:td[d]-ref for d in td},**{'B_'+k:v for k,v in B.items()},**{'V_'+k:v for k,v in V.items()}); np.savez(E+(f'data/sealed/{name}.npz' if sim is None else 'data/sim/%s_%d_on.npz'%(name,sim['k'])),**Z)
    if sim: return
    std={k:round(float(np.std(np.real(B[k]))),2) for k in FAM}
    print('%-18s %-5s snr %.1f (cat %s) dt %.3f +-%.1f%% a %.2f lag %.1f ms rho int %.1f ext %.2f R %.1f copy %.1f ada %.1f | noise std int %.2f ext %.2f copy %.2f'%(name,'+'.join(W),np.sqrt(tot),(e['network_matched_filter_snr'] or [0])[0],dt0,100*st,a,(td.get('H1',0)-td['L1'])*1e3 if len(W)==2 else 0,rho['int+'],rho['ext+'],rho['R'],rho['copy'],rho['ada'],std['int+'],std['ext+'],std['copy']),flush=True)
if __name__=='__main__' and sys.argv[1]=='prep':
    names=sys.argv[2:] or list(EV); bad=0
    for i,nm in enumerate(names):
        if os.path.exists(E+f'data/prep/{nm}.npz') and len(sys.argv)<3: continue
        try: prep(nm,np.random.default_rng(1000+list(EV).index(nm)))
        except Exception as x: bad+=1; print(nm,'FAIL',type(x).__name__,str(x)[:120],flush=True)
    print('RESULT prep files',len(os.listdir(E+'data/prep')),'of',len(EV),'failed',bad)

A1={'int+':.1,'int-':.1,'ext+':1.2,'R':.05,'copy':.05,'ada':.02}; GR={'int+':np.r_[.02,.04,.06,.08,.1,.12,.15,.2,.3,.5],'ext+':np.r_[.25,.5,.75,1,1.25,1.5,1.8,2.2,3,5],'R':np.r_[.01,.02,.03,.04,.05,.06,.08,.1,.15,.3],'ada':np.r_[.004,.008,.012,.016,.02,.025,.03,.04,.06,.1]}; GR['int-']=GR['int+']; GR['copy']=GR['R']
def lnL(z,rho,p,A): x=A*rho*np.abs(z); return np.log((p*i0e(x)*np.exp(x-(A*rho)**2/2)).sum(-1))
def pt(P,fam): 
    if fam!='ada': return P['ptau']
    q=np.repeat(P['ptau'],7); return q/q.sum()
_g={}
def good(n,fam,P): # noise rule: background windows with a copy-filter peak >= 6 (train: its own peak) are noise bursts and are not used
    k=(n,'ada' if fam=='ada' else 'deep' if fam=='deep' else 'copy')
    if k not in _g: _g[k]=np.nonzero(np.abs(P['B_'+k[1]]).max(1)<6)[0]
    return _g[k]
def names_ok():
    o=[]
    for n in EV:
        p=E+f'data/prep/{n}.npz'
        if not os.path.exists(p): continue
        P=np.load(p); 
        if float(P['snr'])>=8 and len(good(n,'copy',P))>=.8*NB: o.append(n)
    return o
def ulim(To,Ti,gr): e=np.maximum.accumulate(np.r_[0,(Ti>To).mean(1)]); return float(np.interp(.9,e,np.r_[0,gr])) if e.max()>=.9 else np.inf
def calc(fam,NP=1500,seed=3):
    rg=np.random.default_rng(seed); gr=GR[fam]; T0=np.zeros(NP); S0=np.zeros(NP); Ti=np.zeros((len(gr),NP)); Si=np.zeros((len(gr),NP)); inf=[]; 
    for n in names_ok():
        P=np.load(E+f'data/prep/{n}.npz'); r=json.loads(str(P['rho']))[fam]; B=P['B_'+fam][good(n,fam,P)]; p=pt(P,fam); T0+=lnL(B[rg.integers(len(B),size=NP)],r,p,A1[fam]); 
        if fam=='ada': # injections: train built from the copy variants is approximated by the train's own peak shape: shift in spacing only
            pk=np.abs(p-p.max()).argmin(); 
        else:
            for i,a in enumerate(gr):
                z=B[rg.integers(len(B),size=NP)]+a*np.exp(2j*np.pi*rg.random(NP))[:,None]*P['V_'+fam][rg.integers(NV,size=NP)]; Ti[i]+=lnL(z,r,p,A1[fam]); Si[i]+=r*r*(abs(z)**2).max(1)
            S0+=r*r*(abs(B[rg.integers(len(B),size=NP)])**2).max(1)
        inf.append((n,r))
    return T0,Ti,S0,Si,inf
if __name__=='__main__' and sys.argv[1]=='sim':
    os.makedirs(E+'data/sim',exist_ok=True); rg=np.random.default_rng(77); c=0
    for n in sys.argv[3:]:
        for k in range(int(sys.argv[2])):
            t0=load(n)['L1'][1]; g=t0+30+(EV[n]['gps']-t0-60)*rg.random()
            try: prep(n,np.random.default_rng(k),dict(name=n,k=k,gps=g,s=1+.01*rg.normal(),c=.05*rg.normal(),rng=rg)); c+=1
            except Exception as x: print(n,k,'FAIL',type(x).__name__,str(x)[:100],flush=True)
    print('RESULT simulated relativity mergers done',c)
if __name__=='__main__' and sys.argv[1]=='tests':
    for fam in ('int+','int-','ext+','R','copy'):
        T0,Ti,S0,Si,inf=calc(fam); gr=GR[fam]; u=np.array([ulim(t,Ti,gr) for t in T0[:600]]); v=np.array([ulim(t,Si,gr) for t in S0[:600]]); q=np.percentile(u,[16,50,84])
        print('%-5s events %d quad rho %.1f | expected UL90 %.3f (68%%: %.3f-%.3f), with the older statistic %.3f | reach: amplitude seen with p<0.05 half of the time %.3f'%(fam,len(inf),np.sqrt(sum(r*r for _,r in inf)),q[1],q[0],q[2],np.median(v),np.interp(.5,(Ti>np.quantile(T0,.95)).mean(1),gr)),flush=True)
    import glob; pv={}; al=[n for n in EV if os.path.exists(E+f'data/prep/{n}.npz')]; print('events used',len(names_ok()),'left out by the noise rule:',[(n,round(len(good(n,'copy',np.load(E+f'data/prep/{n}.npz')))/NB,2)) for n in al if n not in names_ok()],'| scatter after the rule: %s'%[round(float(np.std(np.real(np.load(E+f'data/prep/{n}.npz')['B_int+'][good(n,'copy',np.load(E+f'data/prep/{n}.npz'))]))),2) for n in names_ok()])
    for fn in sorted(glob.glob(E+'data/sim/*_on.npz')):
        P=np.load(fn[:-7]+'.npz'); Z=np.load(fn); r=json.loads(str(P['rho']))
        for fam in ('int+','ext+','R','copy','ada'): b=lnL(P['B_'+fam][good(fn,fam,P)],r[fam],pt(P,fam),A1[fam]*2); pv.setdefault(fam,[]).append(np.mean(b>=lnL(Z[fam],r[fam],pt(P,fam),A1[fam]*2)))
        if 'free' in Z.files: pv.setdefault('free',[]).append(np.mean(P['B_free']>=Z['free'][0]))
    from scipy.stats import kstest
    for k,v in pv.items(): v=np.array(v); print('relativity mergers in real noise, %-5s n=%d median p %.2f, share p<0.1 %.2f, KS against flat p=%.2f'%(k,len(v),np.median(v),np.mean(v<.1),kstest(v,'uniform')[1]))
    print('RESULT tests done')
