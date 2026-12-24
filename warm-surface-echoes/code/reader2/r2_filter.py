"""Second reader, part 2: GW250114 from raw strain with an own matched filter (IMRPhenomD, mean-of-log noise spectrum, own closed-form barrier or the table of the zip), merger subtracted or cut.
Then own likelihood rows for this event at three distances and both signs, put into the stack in place of program 1's."""
import sys,os,json,numpy as np,lal,lalsimulation as ls
from scipy.special import i0e
from scipy.interpolate import RegularGridInterpolator
H=os.path.dirname(os.path.abspath(__file__))+'/'; E=H+'../../'; G=4.925490947641267e-6; FS=2048; GPS=1420878141.2; NAME='GW250114_082203'
P=np.load(E+f'map/post/{NAME}.npz'); Ms,As=P['final_mass'],np.clip(P['final_spin'],.05,.95); M,a=np.median(Ms),np.median(As); M1,M2,CH=(float(np.median(P[k])) for k in('mass_1','mass_2','chi_eff'))
z=np.load(E+'data/kerr_R2.npz'); tab=RegularGridInterpolator((z['A'],z['W']),z['R2'],bounds_error=False,fill_value=None)
def delay(M,a,k): return 4*(1+1/np.sqrt(1-a*a))*M*G*(np.log(1.8*M*1.98841e30/2.176434e-8)-k*np.log(10))
def bar(w,a,own):
    if own: # greybody of the main tone from its frequency and damping (fits of Berti et al.)
        wr=1.5251-1.1568*(1-a)**.1292; wi=wr/2/(.7+1.4187*(1-a)**-.499); return np.sqrt(1/(1+np.exp(np.clip((w*w-wr*wr)/(wr*wi),-60,60))))
    return np.sqrt(np.clip(np.where(w<.06,1,np.where(w>1.1,0,tab(np.c_[np.full(len(w),a),np.clip(w,.06,1.1)]))),0,1))
def K(f,M,a,sg,own=False):
    w=2*np.pi*f*M*G; s=np.sqrt(1-a*a); rp=1+s; TH=s/(4*np.pi*rp); q=w-a/rp; return bar(w,a,own)*np.exp(-abs(q)/(2*TH)+1j*sg*q/(np.pi*TH)*np.log(np.maximum(abs(q),1e-12)))
def wf(m1,m2,c,f):
    hp,_=ls.SimInspiralChooseFDWaveform(m1*lal.MSUN_SI,m2*lal.MSUN_SI,0,0,c,0,0,c,1e9*lal.PC_SI,0,0,0,0,0,f[1],20.,1024.,20.,None,ls.IMRPhenomD); h=np.zeros(len(f),complex); d=hp.data.data; n=min(len(d),len(h)); h[:n]=d[:n]; return h
D={}
for d in('H1','L1'):
    q=np.load(E+f'data/strain/{NAME}_{d}.npz'); x=np.nan_to_num(q['x']); D[d]=(x-x.mean(),float(q['t0'])); print(d,'samples',len(x),'t0-gps',round(float(q['t0'])-GPS,2),'nan',int(np.isnan(q['x']).sum()))
t0=D['H1'][1]; assert D['L1'][1]==t0; N=len(D['H1'][0]); T=N/4096; n=int(T*FS); f=np.arange(n//2+1)/T; band=(f>=20)&(f<=900); S={}; Y={}
for d,(x,_) in D.items():
    m=8*4096; w=.5-.5*np.cos(2*np.pi*np.arange(m)/m); R=[abs(np.fft.rfft(x[i:i+m]*w))**2 for i in range(0,N-m+1,m//2) if abs(t0+(i+m/2)/4096-GPS)>10]; R=np.array(R)
    p=np.exp(np.mean(np.log(R),0)+.5772157)*2/(4096*(w**2).sum()); S[d]=np.interp(f,np.arange(m//2+1)/8,p); e=np.minimum(1,np.minimum(np.arange(N),np.arange(N)[::-1])/8192); Y[d]=np.fft.rfft(x*e)[:len(f)]/4096; del R
tm=np.arange(n)/FS+t0-GPS; near=np.abs(tm)<.3
def fit(m1,m2,c,full=False):
    h=wf(m1,m2,c,f); o={}; tot=0
    for d in Y:
        Nn=4*np.sum(abs(h[band])**2/S[d][band])/T; q=np.where(band,4*Y[d]*np.conj(h)/S[d],0); y=np.fft.ifft(np.r_[q,np.zeros(n-len(f))])*FS; j=np.nonzero(near)[0]; j=j[np.argmax(abs(y[j]))]; al,be,ga=abs(y[j-1:j+2]); dj=.5*(al-ga)/(al-2*be+ga)
        c_=y[j]; tj=(j+dj)/FS; Y_=np.sum(q*np.exp(2j*np.pi*f*tj))/T; o[d]=(Y_/Nn,tj); tot+=abs(Y_)**2/Nn
    return (tot,o,h) if full else tot
b=max(((fit(M1*s,M2*s,np.clip(CH+c,-.8,.8)),s,c) for s in(.96,.98,1,1.02,1.04) for c in(-.1,0,.1)),key=lambda v:v[0]); tot,o,h=fit(M1*b[1],M2*b[1],CH+b[2],True); print('merger SNR %.2f mass factor %.2f dchi %.1f  t_H-t_L %.2f ms'%(tot**.5,b[1],b[2],(o['H1'][1]-o['L1'][1])*1e3)); ref=min(v[1] for v in o.values())
def trace(sg,mode='sub',own=False):
    kk=K(f,M,a,sg,own); q=0; r=0
    for d in Y:
        y=Y[d]-np.where(band,o[d][0]*h*np.exp(-2j*np.pi*f*o[d][1]),0) if mode=='sub' else np.fft.rfft(np.fft.irfft(np.where(band,Y[d]/np.sqrt(S[d]),0),n)*FS*.5*(1+np.tanh((np.arange(n)/FS-o[d][1]-.12)/.01)))/FS*np.sqrt(S[d])
        u=np.where(band,o[d][0]*h*kk,0); r+=4*np.sum(abs(u)**2/S[d])/T; q=q+4*y*np.conj(u)/S[d]*np.exp(2j*np.pi*f*(o[d][1]-ref))
    r=np.sqrt(r); return np.fft.ifft(np.r_[q,np.zeros(n-len(f))])*FS/r,r
L=np.load(E+f'map/sealed/{NAME}.npz'); lt=float(L['trace_t0'])+np.arange(815)/FS; J=json.load(open(E+f'map/out/{NAME}.json')); on=ref*FS; Z={}
dl=delay(Ms,As,0.); d0=delay(M,a,0.); print('delay at the Planck length %.1f ms, 1 sigma %.1f ms, per power of ten %.2f ms'%(d0*1e3,dl.std()*1e3,(delay(M,a,0.)-delay(M,a,1.))*1e3))
off=np.random.default_rng(5).choice(np.nonzero((np.abs(tm)>12)&(np.arange(n)>8*FS)&(np.arange(n)<n-8*FS))[0],20000)
for sg,l in((1,'trace_p'),(-1,'trace_m')):
    kk=np.where(band,K(f,M,a,sg),0); u=sum(abs(o[d][0]*h)**2/S[d] for d in Y); gd=np.fft.ifft(np.r_[np.where(band,u*kk,0),np.zeros(n-len(f))]); g=np.argmax(abs(np.r_[gd[-200:],gd[:200]]))-200; print('sign %+d: the echo as filtered peaks %.1f ms from its nominal delay (phase factor) = %.2f powers of ten in distance'%(sg,g/FS*1e3,g/FS/(delay(M,a,0.)-delay(M,a,1.))))
    for mode,own in(('sub',False),('sub',True),('cut',False)):
        zz,r=trace(sg,mode,own); idx=on+lt*FS; i0=np.floor(idx).astype(int); w=idx-i0; me=zz[i0]*(1-w)+zz[i0+1]*w; la=L[l]; ph=np.vdot(me,la)/abs(np.vdot(me,la)); s=(lt>.15)
        of=off if mode=='sub' else off[off>on+12*FS]; sc=float(np.std(np.r_[zz[of].real,zz[of].imag])); jj=np.argmin(abs(lt-d0)); win=abs(lt-d0)<2*dl.std(); jw=np.nonzero(win)[0]; jm=jw[np.argmax(abs(me[jw]))]; jl=jw[np.argmax(abs(la[jw]))]; rl=J['rho']['int+' if sg>0 else 'int-']
        print('sign %+d %s barrier %s: loudness full echo %.2f (lane %.2f), noise scatter %.3f | overlap of the traces %.3f | at the Planck delay |A| = %.3f +- %.3f (lane %.3f +- %.3f) | largest within 2 sigma: %.3f at %.1f ms (lane %.3f at %.1f ms)'%(sg,mode,'own' if own else 'table',r,rl,sc,abs(np.vdot(me[s],la[s]))/np.sqrt(np.vdot(me[s],me[s]).real*np.vdot(la[s],la[s]).real),abs(me[jj])/r,sc/r,abs(la[jj])/rl,1/rl,abs(me[jm])/r,lt[jm]*1e3,abs(la[jl])/rl,lt[jl]*1e3))
        if mode=='sub' and not own: Z[sg]=(zz,r)
# ---- own likelihood rows
AG=np.array([0,.03,.05,.07,.09,.11,.14,.18,.24,.35]); rg=np.random.default_rng(424242); NB=600; f8=np.arange(8*FS//2+1)/8.; b8=(f8>=20)&(f8<=900); h8=wf(M1*b[1],M2*b[1],CH+b[2],f8); S8={d:np.interp(f8,f,S[d]) for d in S}; KG=np.arange(-13,35.01,.5); NT=60000
def lnL(q,p,x): y=x*q; e=np.log(i0e(y))+y-x*x/2; m=e.max(1,keepdims=True); return np.log((np.exp(e-m)*p).sum(1))+m[:,0]
def limit(T,t,cut=.1):
    c=np.array([np.mean(x<=t) for x in T]); r=c/max(c[0],1e-9); i=np.nonzero(r<=cut)[0]
    if not len(i): return np.inf
    i=i[0]; u,v=np.log(max(r[i-1],1e-5)),np.log(max(r[i],1e-5)); return AG[i-1]+(AG[i]-AG[i-1])*(u-np.log(cut))/(u-v)
names=sorted(x[:-4] for x in os.listdir(E+'map/out') if x.endswith('.npz')); res={}
cen=rg.choice(np.nonzero((np.abs(tm)>10)&(np.arange(n)>7*FS)&(np.arange(n)<n-7*FS))[0],NB,replace=False)
for sg,fam in((1,'int+'),(-1,'int-')):
    zz,r=Z[sg]; pick=rg.integers(len(Ms),size=40); K0=K(f8,M,a,sg); V=[]
    for i in pick: c=sum(abs(o[d][0])**2*4*np.where(b8,abs(h8)**2*K(f8,Ms[i],As[i],sg)*np.conj(K0)/S8[d],0) for d in Y); y=np.fft.ifft(np.r_[c,np.zeros(8*FS-len(c))])*FS/r; V.append(np.r_[y[-600:],y[:601]])
    V=np.pad(np.array(V),((0,0),(1,1))); vi=rg.integers(40,size=NB); ph=np.exp(2j*np.pi*rg.random(NB))
    for k in(0,5,27):
        dk=delay(Ms,As,k); lo,hi=int(np.percentile(dk,.2)*FS)-6,int(np.percentile(dk,99.8)*FS)+7; g=np.arange(lo,hi); p=np.array([np.mean(np.exp(-.5*((x/FS-dk)/.001)**2)) for x in g]); p/=p.sum()
        zb=zz[cen[:,None]+g]; zo=zz[int(round(on))+g][None]; dv=np.array([delay(Ms[i],As[i],k) for i in pick])[vi]; lag=np.clip(g[None]-np.round(dv*FS).astype(int)[:,None]+601,0,V.shape[1]-1); sig=V[vi[:,None],lag]*ph[:,None]
        me=np.array([lnL(abs(zb+x*sig),p,.1*r) for x in AG]); to=lnL(abs(zo),p,.1*r)[0]; j=int(np.argmin(abs(KG-k))); la=np.load(E+f'map/out/{NAME}.npz')[fam][j]; lo_=float(L[fam][j,0])
        Tm=np.zeros((10,NT)); Tl=0; t=0.; q=np.random.default_rng(99+k)
        for nm in names:
            if nm==NAME: continue
            Tm+=np.load(E+f'map/out/{nm}.npz')[fam][j][:,q.integers(600,size=NT)]; t+=float(np.load(E+f'map/sealed/{nm}.npz')[fam][j,0])
        i=q.integers(600,size=NT); A=limit(Tm+me[:,i],t+to); B=limit(Tm+la[:,i],t+lo_)
        res[f'{fam} {k}']=[A,B]; print('%s k=%2d GW250114: my T %.2f lane %.2f | median T noise %.2f/%.2f, echo 0.11 %.2f/%.2f, 0.18 %.2f/%.2f | alone: limit %.3f / %.3f | all 42 with my GW250114 %.3f, with the lane\'s %.3f'%(fam,k,to,lo_,np.median(me[0]),np.median(la[0]),np.median(me[5]),np.median(la[5]),np.median(me[7]),np.median(la[7]),limit(me,to),limit(la,lo_),A,B),flush=True)
json.dump(res,open(H+'r2_filter.json','w')); print('RESULT filter done')
