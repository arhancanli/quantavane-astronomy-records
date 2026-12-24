# FORECAST of echo limits. Uses catalogue loudness + noise EARLIER than 8 s before each merger. Reads nothing after a merger.
import json,glob,os,csv,sys,numpy as np, lal, lalsimulation as ls
from scipy.signal import welch
H=E=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; RD=E+'data/'; MT=4.925490947641267e-6
T=8; fs=4096; f=np.arange(T*1024+1)/T; df=1/T; band=(f>=20)&(f<=1000)
def wave(m1,m2):
    hp,_=ls.SimInspiralChooseFDWaveform(m1*lal.MSUN_SI,m2*lal.MSUN_SI,0,0,0,0,0,0,1e9*lal.PC_SI,0,0,0,0,0,df,15.,1024.,20.,None,ls.IMRPhenomXAS)
    h=np.zeros(len(f),complex); d=hp.data.data; n=min(len(d),len(h)); h[:n]=d[:n]; return h
def qnm(a): return 1.5251-1.1568*(1-a)**.1292, .7000+1.4187*(1-a)**-.4990   # Berti 220: M w, Q
def tortoise_delay(a,Mf): # round trip from the barrier to a Planck length outside the horizon (Abedi 2017, eq. 6), seconds
    return 4*Mf*MT*2*(1+1/np.sqrt(1-a*a))/2*np.log(1.8*1.0*Mf*1.989e30/2.176e-8)*0.5*2*0.5*2/ (1) if False else 4*Mf*MT*(1+(1-a*a)**-.5)*np.log(1.8*Mf*1.989e30/2.176e-8)
rows=[]; spec={}
for t in json.load(open(RD+'targets.json')):
    iS=np.zeros(len(f)); nd=0
    for d in ('H1','L1'):
        p=RD+f"strain/{t['name']}_{d}.npz"
        if not os.path.exists(p): continue
        z=np.load(p); k=z.files; x=z['x'] if 'x' in k else z[k[0]]; t0=float(z['t0']) if 't0' in k else float(z[k[1]])
        x=x[:int((t['gps']-8-t0)*fs)]; x=np.asarray(x,float)                      # ONLY noise before the merger
        n=T*fs; seg=[x[i:i+n] for i in range(0,len(x)-n+1,n//2)]; seg=[s for s in seg if np.isfinite(s).all()]
        if len(seg)<8: continue
        w=np.hanning(n); P=np.median([np.abs(np.fft.rfft((s-s.mean())*w)[:len(f)])**2 for s in seg],0)/np.log(2)*2/(fs*(w**2).sum())
        iS+=np.where(band,1/P,0); nd+=1
    if nd==0: continue
    M=t['m1']+t['m2']; eta=t['m1']*t['m2']/M**2; a=2*3**.5*eta-3.871*eta**2+4.028*eta**3; Mf=M*(1-.0572*4*eta*.98)   # detector frame, spinless holes
    h=wave(t['m1'],t['m2']); ip=lambda x: np.sqrt(4*df*np.sum(np.abs(x)**2*iS)); c=t['snr']/ip(h); h=h*c
    tt=np.arange(2*(len(f)-1))/2048.; roll=np.exp(-2j*np.pi*f*(T-2)); ht=np.fft.irfft(h*roll)*2048; ipk=np.argmax(np.abs(ht)); ts=tt-tt[ipk]; m=M*MT
    def cut(t0,wd=5): return np.fft.rfft(ht*.5*(1+np.tanh((ts-t0*m)/(wd*m/2))))/2048
    hm=cut(-10); w=2*np.pi*f*Mf*MT; wr,Q=qnm(a); wi=wr/2/Q; G=1/(1+np.exp(-np.pi*(w-wr)/wi)); RB=np.sqrt(1-G)
    rp=1+np.sqrt(1-a*a); OH=a/2/rp; k=w-2*OH; TH=np.sqrt(1-a*a)/rp/4/np.pi; Rw=np.exp(-np.abs(k)/2/TH)
    X=dict(full=h,copy=hm,copy0=cut(0),intB=h*RB*Rw,intR=hm*RB,extR=hm*G/np.maximum(RB,1e-2)*(w<1),extB=h*G/np.maximum(RB,1e-2)*Rw*(w<1))
    r={k:float(ip(v)) for k,v in X.items()}; r.update(name=t['name'],group=t['group'],snr=t['snr'],a=a,Mf=Mf,nd=nd,dt=tortoise_delay(a,Mf)); rows.append(r)
    for k in ('copy','intB','intR'): spec[t['name']+'|'+k]=(np.abs(X[k])**2*iS)
riv={}
for r in csv.DictReader(open(E+'data/rival/x17/results/v17_by_event.csv')):
    if r['sign']=='+' and r['excluded']=='False': riv[r['event']]=(float(r['rho_pred_int']),float(r['rho_pred_ext']),r['sample'])
json.dump(dict(rows=rows,riv=riv),open(E+'data/forecast_rho.json','w'),indent=1); np.savez(E+'data/forecast_spec.npz',f=f,**spec)
print('%-20s nd  snr   copy copy0 | intR  extR | intB rival | extB rival  delay_s'%'event')
for r in rows:
    q=riv.get(r['name'],(0,0)); print('%-20s %d %5.1f %6.1f %5.1f | %5.1f %5.1f | %5.1f %5.1f | %5.2f %5.2f  %.3f'%(r['name'],r['nd'],r['snr'],r['copy'],r['copy0'],r['intR'],r['extR'],r['intB'],q[0],r['extB'],q[1],r['dt']))
print('RESULT events',len(rows),'rival events',len(riv),'quad sum rival int %.1f'%np.sqrt(sum(v[0]**2 for v in riv.values())))
