"""Program A, step 2: search for the period in each sector alone, then one frequency for all eight sectors together.
Method: Lomb-Scargle power from 5 to 215 cycles a day; the power of all sectors added with one phase (coherent sum); a second look with folding into 16 phase bins (chi^2). No use is made of program B or of its ephemeris.
Reads data/curve_a_sNNN.csv, writes results/a_clock.json. usage: python a_clock.py"""
import json,os,sys,numpy as np; from astropy.timeseries import LombScargle
H=os.path.dirname(os.path.abspath(__file__)); D=os.path.join(H,'..','data',''); R=os.path.join(H,'..','results',''); tau=2*np.pi; O={}; L={}; STEP={7:1800,33:600,34:600}
def gain(t,f,dt,win=1/24.):
    """what the running mean of about one hour and the length of a frame leave of a wave of frequency f"""
    n=max(3,int(round(win/dt))|1); return (1-np.sin(np.pi*f*n*dt)/(n*np.sin(np.pi*f*dt)))*abs(np.sinc(f*dt))
def fold(t,y,f,nb=16): b=((t*f)%1*nb).astype(int); n=np.maximum(np.bincount(b,minlength=nb),1); m=np.bincount(b,y,nb)/n; return ((m-y.mean())**2*n).sum()/y.var()
for s in (7,33,34,61,87,88,109,110):
    t,y=np.loadtxt(D+'curve_a_s%03d.csv'%s,delimiter=',',skiprows=1).T; y=y-y.mean(); dt=STEP.get(s,200)/86400; L[s]=(t,y,dt); top=min(215,.5/dt-.2); fr=np.arange(5,top,.004); p=LombScargle(t,y).power(fr,method='fast',assume_regular_frequency=True,normalization='psd')/y.var()
    # sector 7 has 30 min frames: 30.06 lies above half the frame rate (24), so the highest peak there is its mirror image at 48 - 30.06 = 17.94
    j=int(p.argmax()); g=np.arange(30.0,30.13,.0004); q=LombScargle(t,y).power(g,normalization='psd')/y.var(); k=int(q.argmax()); fb=g[k]; c=np.linalg.lstsq(np.c_[np.ones(len(t)),np.cos(tau*fb*(t-t.mean())),np.sin(tau*fb*(t-t.mean()))],y,rcond=None)[0]; a=np.hypot(c[1],c[2]); r=y-a*np.cos(tau*fb*(t-t.mean())-np.arctan2(c[2],c[1])); ef=np.sqrt(6/len(t))*r.std()/(np.pi*np.ptp(t)*a)
    # second period after the clock and its double are out
    B=np.c_[np.ones(len(t)),np.cos(tau*fb*t),np.sin(tau*fb*t),np.cos(2*tau*fb*t),np.sin(2*tau*fb*t)]; x=y-B@np.linalg.lstsq(B,y,rcond=None)[0]; h=np.arange(12.7,13.7,.002); z2=LombScargle(t,x).power(h,normalization='psd')/x.var(); w=np.arange(30.055,30.0715,.0005); X2=max(fold(t,y,f) for f in w)
    O[s]=dict(frames=len(t),step_s=dt*86400,best_5_215=float(fr[j]),z=float(p[j]),f=float(fb),e_f=float(ef),amp=float(a/gain(t,fb,dt)),e_amp=float(np.sqrt(2/len(t))*r.std()/gain(t,fb,dt)),gain=float(gain(t,fb,dt)),fold_chi2=float(X2),f2=float(h[z2.argmax()]),z2=float(z2.max())); print(s,{k:round(v,4) for k,v in O[s].items()},flush=True)
# one frequency and one phase for everything: each sector gets the weight amplitude/variance, so weak years count less
def co(f,S): 
    X=np.zeros(len(f),complex)
    for s in S: t,y,dt=L[s]; g=gain(t,30.063,dt); u=O[s]['amp']*g/y.var(); X+=np.array([(y*np.exp(-1j*tau*v*(t-3618.9))).sum() for v in f])*u
    N=sum(len(L[s][0])*(O[s]['amp']*gain(None,30.063,L[s][2]))**2/2/L[s][1].var() for s in S); return X,N
def best(S):
    f=np.arange(30.0615,30.0650,2e-5); X,N=co(f,S); P=np.abs(X)**2; j=int(P.argmax()); far=np.abs(f-f[j])>1.5e-4; sec=P[far].max()/P[j]; g=np.arange(f[j]-3e-5,f[j]+3e-5,2e-7); X,N=co(g,S); P=np.abs(X)**2; j=int(P.argmax()); return g[j],(np.angle(X[j])/tau),sec
S=list(L); f,ph,sec=best(S); jk=np.array([best([s for s in S if s!=x])[0] for x in S]); e=np.sqrt((len(S)-1)/len(S)*((jk-jk.mean())**2).sum()); tm=3618.9+((-ph)%1)/f
O['all']=dict(f=float(f),e_f=float(e),P_min=float(1440/f),second_peak=float(sec),tmax=float(2457000+tm)); print('all sectors: f %.6f +- %.6f, P %.5f min, next best frequency has %.2f of the power, maximum near T0: %.5f'%(f,e,1440/f,sec,2457000+tm))
for s in S:   # time of maximum in each sector against program A's own steady period
    t,y,dt=L[s]; c=np.linalg.lstsq(np.c_[np.ones(len(t)),np.cos(tau*f*(t-tm)),np.sin(tau*f*(t-tm))],y,rcond=None)[0]; p=np.arctan2(c[2],c[1])/tau; O[s]['omc_s']=float(p/f*86400); O[s]['e_omc_s']=float(np.sqrt(2/len(t))*y.std()/np.hypot(c[1],c[2])/tau/f*86400)
print('early or late (s):',{s:(round(O[s]['omc_s'],1),round(O[s]['e_omc_s'],1)) for s in S})
json.dump(O,open(R+'a_clock.json','w'),indent=1); print('RESULT a_clock',len(O))
