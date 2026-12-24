# Referee's own echo filter. usage: ref_echo.py all | inj NAME A nphase. Output check2/out/NAME.npz : filter output per detector, on source and at NBG quiet times.
import numpy as np,json,os,sys,time,lal,lalsimulation as ls
from scipy.interpolate import RegularGridInterpolator as RG
from scipy.signal.windows import tukey,hann
E=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; O=E+'check2/out_ext/'; os.makedirs(O,exist_ok=True); EV=json.load(open(E+'data/ev.json')); G=lal.MTSUN_SI; FS=2048; NBG=500; NV=24
b=np.load(E+'check2/barrier.npz'); RM=RG((b['A'],b['W']),np.sqrt(np.abs(b['R2'])),bounds_error=False,fill_value=None); RP=RG((b['A'],b['W']),b['ph'],bounds_error=False,fill_value=None); WL,WH=b['W'][0],b['W'][-1]
# remnant from LVK posterior samples (5,50,95 per cent, as listed in the older search's param_uncertainty_top5_pe.csv)
PE={'GW250114_082203':(.68,.0076,68.3,.55),'GW240920_124024':(.68,.023,79.2,1.5),'GW230814_230901':(.675,.0137,62.6,.91),'GW231226_101520':(.665,.0243,87.6,1.9),'GW241127_061008':(.565,.058,101.,4.3)}
def spin(m1,m2,chi): # Healy-type independent check not needed: Rezzolla-Barausse equal aligned spins
    q=m2/m1; e=q/(1+q)**2; a=chi*(1+q*q)/(1+q*q); return min(max(a+a*e*(-.1229*a+.4537*e-2.8904)+e*(2*3**.5-3.5171*e+2.5763*e*e),.42),.90)
def delay(a,M): return 4*M*G*(1+1/np.sqrt(1-a*a))*np.log(1.8*M*lal.MSUN_SI/2.176434e-8)
def kern(a,M,f,sign,phase=False,flat=False):
    w=2*np.pi*f*M*G; q=np.c_[np.full(len(f),a),np.clip(w,WL,WH)]; R=np.where(w>1.05,0,np.where(w<WL,1,RM(q))); rp=1+np.sqrt(1-a*a); k=w-a/rp; TH=(rp-1)/(4*np.pi*rp)
    R0=R
    if phase: R=R*np.exp(-1j*(RP(q)-float(RP((a,min(a/rp,.95))))))  # LAL sign of time: complex conjugate; constant phase dropped
    if flat: return R
    if sign<0: R=np.where(w>1.,0,(1-R0**2)/np.maximum(R0,1e-4)); sign=1
    return R*np.exp(-abs(k)/(2*TH)+sign*1j*k/(np.pi*TH)*np.log(np.maximum(abs(k),1e-12)))
def wave(m1,m2,chi,f,ap=ls.IMRPhenomXAS):
    h,_=ls.SimInspiralChooseFDWaveform(m1*lal.MSUN_SI,m2*lal.MSUN_SI,0,0,chi,0,0,chi,1e9*lal.PC_SI,0,0,0,0,0,f[1],18.,1024.,20.,None,ap); d=h.data.data; o=np.zeros(len(f),complex); n=min(len(d),len(o)); o[:n]=d[:n]; return o
def strain(n):
    D={}
    for d in ('H1','L1'):
        for p in (E+'data/strain/'):
            if os.path.exists(p+f'{n}_{d}.npz'): z=np.load(p+f'{n}_{d}.npz'); D[d]=[z['x'].astype(float),float(z['t0'])]; break
    return D
def go(n,inj=None,seed=0):
    e=EV[n]; z=1+e['redshift'][0]; m1,m2,chi=e['mass_1_source'][0]*z,e['mass_2_source'][0]*z,e['chi_eff'][0]; gps=e['gps']; rg=np.random.default_rng(900+seed+sum(map(ord,n))); D=strain(n); S={}; X={}; ok=None; T=None
    if n in PE: a,sa,Mf,sM=PE[n]
    else: a=spin(m1,m2,chi); Mf=e['final_mass_source'][0]*z; sa=np.hypot(.6*max(map(abs,e['chi_eff'][1:]))/1.645,.02); sM=max(map(abs,e['final_mass_source'][1:]))/1.645*z
    dt=delay(a,Mf); f8=np.arange(8193)/8.; bd8=(f8>=20)&(f8<=900)
    if inj: # raw-strain echo on top of the real merger, before anything else is done; size and phase from a first pass
        p=np.load(O+n+'.npz')
        for d in D:
            x,t0=D[d]; N=len(x); f=np.arange(int(N/4096*1024)+1)*4096/N; h=wave(p['m1'],p['m2'],float(p['chi']),f)*kern(inj['a'],inj['M'],f,1,True)*p['C_'+d]*inj['A']*np.exp(1j*inj['phi']-2j*np.pi*f*(float(p['t_'+d])+inj['dt']-t0)); H=np.zeros(N//2+1,complex); H[:len(f)]=h; D[d][0]=x+np.fft.irfft(H,N)*4096
    for d,(x,t0) in list(D.items()):
        bad=~np.isfinite(x); x=np.where(bad,0,x); N=len(x); m=8*4096; w=hann(m,False); P=[]
        for i in range(0,N-m+1,m//2):
            if abs(t0+(i+m/2)/4096-gps)<10 or bad[i:i+m].any() or np.std(x[i:i+m])==0: continue
            s=x[i:i+m]; P.append(np.abs(np.fft.rfft((s-s.mean())*w))[:8193]**2)
        if len(P)<20: del D[d]; continue
        S[d]=np.median(P,0)/np.log(2)*2/(4096*(w**2).sum()); T=N/4096; g=np.ones(int(T*FS),bool)
        for u in np.unique(np.nonzero(bad)[0]//4096): g[max(0,(u-4)*FS):(u+5)*FS]=False
        ok=g if ok is None else ok&g; X[d]=np.fft.rfft((x-x.mean())*tukey(N,8/T))[:int(T*1024)+1]/4096
    t0=list(D.values())[0][1]; n_=int(T*FS); f=np.arange(int(T*1024)+1)/T; bd=(f>=20)&(f<=900); Sf={d:np.interp(f,f8,S[d]) for d in S}; W={d:np.where(bd,X[d]/np.sqrt(Sf[d]),0) for d in S}; tw={d:np.fft.irfft(W[d],n_)*FS for d in S}
    # merger fit on whitened data -5.. +0.10 s
    i0=int(round((gps-t0-5)*FS)); gate=np.arange(8*FS)<5.10*FS; w8={d:np.fft.rfft(tw[d][i0:i0+8*FS]*gate)/FS for d in S}
    def fit(M1,M2,c):
        h=wave(M1,M2,c,f8); tot=0; o={}
        for d in S:
            u=np.where(bd8,h/np.sqrt(S[d]),0); nn=4*np.sum(abs(u)**2)/8; Y=np.fft.ifft(np.r_[4*w8[d]*u.conj(),np.zeros(8*FS-8193)])*FS; j=np.arange(int(4.85*FS),int(5.1*FS)); k=j[np.argmax(abs(Y[j]))]; o[d]=(Y[k]/nn,gps-5+k/FS); tot+=abs(Y[k])**2/nn
        return tot,o
    B=max(((fit(m1*s,m2*s,np.clip(chi+c,-.8,.8))[0],s,c) for s in np.linspace(.92,1.08,9) for c in (-.24,-.16,-.08,0,.08,.16,.24)),key=lambda v:v[0]); m1*=B[1]; m2*=B[1]; chi=float(np.clip(chi+B[2],-.8,.8)); tot,o=fit(m1,m2,chi); C={d:o[d][0] for d in o}; td={d:o[d][1] for d in o}; ref=np.mean(list(td.values()))
    h=wave(m1,m2,chi,f); h8=wave(m1,m2,chi,f8); tg=np.arange(n_)/FS+t0
    use=ok&(tg>t0+8)&(tg<t0+T-12)&~((tg>gps-9)&(tg<gps+7)); tb=rg.choice(np.nonzero(use)[0],NBG)
    out={}; r={}; half=.20; lag=np.arange(int((1-half)*dt*FS),int((1+half)*dt*FS)+1); lon=np.arange(int(.05*FS),int(1.3*dt*FS),2); drs=[(a+sa*rg.normal(),Mf+sM*rg.normal(),1+.01*rg.normal()) for _ in range(NV)]; drs=[(float(np.clip(x,.42,.9)),y,u) for x,y,u in drs]
    jr=int(round((ref-t0)*FS))
    for d in S:
        c=C[d]; ph=np.exp(2j*np.pi*f*(td[d]-t0)); hw=np.where(bd,c*h/np.sqrt(Sf[d]),0)
        res=np.fft.irfft(W[d]-hw*ph.conj(),n_)*FS; g1=np.ones(n_); s_=tg-td[d]; g1=np.where((s_>-1.5)&(s_<.6),.5*(1+np.tanh((s_-.10)/.008)),1.); wg=np.fft.rfft(res*g1)/FS; wo=np.fft.rfft(tw[d]*g1)/FS # subtracted and gated / only gated
        for tag,K in (('p',kern(a,Mf,f,1)),('m',kern(a,Mf,f,-1)),('R',kern(a,Mf,f,1,flat=True))):
            u=hw*K; r[tag+d]=4*np.sum(abs(u)**2)/T; F=lambda w_:(np.fft.ifft(np.r_[4*w_*u.conj()*ph*np.exp(-2j*np.pi*f*(ref-t0))*np.exp(2j*np.pi*f*(ref-t0)),np.zeros(n_-len(f))])*FS)  # peak at time (delay) after td -> index delay*FS
            y=F(wg); y2=F(wo) if tag!='R' else None
            q=lag if tag!='R' else lon; out[f'Z{tag}_{d}']=y[q].astype(np.complex64)
            if tag!='R': out[f'G{tag}_{d}']=y2[q].astype(np.complex64)
            y0=F(np.fft.rfft(res)/FS); out[f'B{tag}_{d}']=np.array([y0[(k-jr+q)%n_] for k in (tb if tag!='R' else tb[:250])]).astype(np.complex64)
            if tag=='p': out['L_'+d]=y[lon].astype(np.complex64); out['LB_'+d]=np.array([y0[(k-jr+lon)%n_] for k in tb[:250]]).astype(np.complex64)
        hh=np.where(bd8,abs(c)**2*abs(h8)**2/S[d],0)
        for tag,sg in (('p',1),('m',-1)):
            K0=kern(a,Mf,f8,sg); vv=[]
            for x,y_,u_ in drs:
                q=np.fft.ifft(np.r_[4*hh*kern(x,y_,f8,sg,True)*K0.conj(),np.zeros(8*FS-8193)])*FS; vv.append(q[np.round(lag-delay(x,y_)*u_*FS).astype(int)%(8*FS)])
            out[f'V{tag}_{d}']=np.array(vv).astype(np.complex64)
    if inj: 
        y=sum(out['Zp_'+d] for d in S); rr=np.sqrt(sum(r['p'+d] for d in S)); return y/rr,rr,lag/FS,{d:abs(C[d]) for d in S}
    np.savez(O+n+'.npz',dt=dt,a=a,Mf=Mf,sa=sa,sM=sM,m1=m1,m2=m2,chi=chi,snr=np.sqrt(tot),lag=lag/FS,lon=lon/FS,r=json.dumps(r),dv=[delay(x,y)*u for x,y,u in drs],**{'C_'+d:C[d] for d in C},**{'t_'+d:td[d] for d in td},**out)
    q=np.sqrt(sum(r['p'+d] for d in S)); bg=sum(out['Bp_'+d] for d in S)/q; print('%-18s %s snr %.1f a %.3f Mf %.1f dt %.4f rho %.2f noise sd %.3f on max|z| %.2f'%(n,'+'.join(S),np.sqrt(tot),a,Mf,dt,q,bg.real.std(),abs(sum(out['Zp_'+d] for d in S)/q).max()),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='inj':
        n=sys.argv[2]; A=float(sys.argv[3]); p=np.load(O+n+'.npz'); a,M=float(p['a']),float(p['Mf']); dt=float(p['dt']); z0=sum(p['Zp_'+d] for d in ('H1','L1') if 'Zp_'+d in p.files); r0=json.loads(str(p['r'])); r0=np.sqrt(sum(v for k,v in r0.items() if k[0]=='p')); z0=z0/r0
        for i in range(int(sys.argv[4])):
            phi=2*np.pi*i/int(sys.argv[4])+.3; y,rr,lag,c=go(n,dict(A=A,a=a,M=M,dt=dt,phi=phi)); dz=y*rr/r0-z0; j=np.argmax(abs(dz)); print('%s echo A=%.2f phase %.2f in raw strain: recovered size %.3f of the injected, phase error %+.2f rad, at %+.1f ms; full |z| there %.2f (rho %.1f, x A = %.2f)'%(n,A,phi,abs(dz[j])/r0/A,np.angle(dz[j]*np.exp(-1j*phi)),1e3*(lag[j]-dt),abs(y[j]),rr,rr*A),flush=True)
        print('RESULT inj',n); sys.exit()
    t=time.time(); bad=0; names=sys.argv[2:] or list(EV)
    for n in names:
        try: go(n)
        except Exception as x: bad+=1; print(n,'FAIL',repr(x)[:200],flush=True)
    print('RESULT referee filter: files',len([x for x in os.listdir(O) if x.endswith('.npz')]),'of',len(EV),'failed',bad,'time %.0f s'%(time.time()-t))
