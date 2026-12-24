# Own test of the 2016 train: copies of the merger, cut at -0.1 Dt before the peak, first 0.1 x merger, each next x 0.9, signs - + - +, 10 echoes. Phase and size fixed (as in 1612.00266) and phase free.
import sys; sys.argv=['x','none']; exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'ref_echo.py')).read().split("if __name__=='__main__'")[0])
def run(n,NBG=300,A=.1):
    p=np.load(O+n+'.npz'); e=EV[n]; gps=e['gps']; dt=float(p['dt']); rg=np.random.default_rng(6); Y=0; R=0; per={}
    D={d:v for d,v in strain(n).items() if 'C_'+d in p.files}
    for d,(x,t0) in D.items():
        bad=~np.isfinite(x); x=np.where(bad,0,x); m=8*4096; w=hann(m,False); P=[]
        for i in range(0,len(x)-m+1,m//2):
            s=x[i:i+m]
            if abs(t0+(i+m/2)/4096-gps)<10 or bad[i:i+m].any() or s.std()==0: continue
            P.append(np.abs(np.fft.rfft((s-s.mean())*w))[:8193]**2)
        S=np.median(P,0)/np.log(2)*2/(4096*(w**2).sum()); T=len(x)/4096; f=np.arange(int(T*1024)+1)/T; n_=int(T*FS); bd=(f>=20)&(f<=900); Sf=np.interp(f,np.arange(8193)/8.,S); W=np.where(bd,np.fft.rfft((x-x.mean())*tukey(len(x),8/T))[:len(f)]/4096/np.sqrt(Sf),0)
        h=wave(float(p['m1']),float(p['m2']),float(p['chi']),f)*p['C_'+d]; td=float(p['t_'+d])-t0
        # copy cut at -0.1 dt before its peak
        ht=np.fft.irfft(h*np.exp(-2j*np.pi*f*T/2),n_)*FS; t=np.arange(n_)/FS-T/2; c=np.fft.rfft(ht*.5*(1+np.tanh((t+.1*dt)/.004)))/FS*np.exp(2j*np.pi*f*T/2)
        u=np.where(bd,c/np.sqrt(Sf),0); hw=np.where(bd,h/np.sqrt(Sf),0); ph=np.exp(2j*np.pi*f*td); r=np.fft.irfft(W-hw*ph.conj(),n_)*FS; s_=np.arange(n_)/FS-td; g=np.where((s_>-1.5)&(s_<.5),.5*(1+np.tanh((s_-.08)/.006)),1.); w1=np.fft.rfft(r*g)/FS
        Y=Y+np.fft.ifft(np.r_[4*w1*u.conj()*ph,np.zeros(n_-len(f))])*FS; R+=4*np.sum(abs(u)**2)/T
    k=np.arange(10); a=A*.9**k*(-1.)**(k+1); a=-a if False else a; sig=np.sqrt(R*np.sum(a**2)); st=np.hypot(p['sM']/p['Mf'],p['a']*p['sa']/(1-p['a']**2)**1.5/(1+1/np.sqrt(1-p['a']**2))); st=float(np.hypot(st,.01))
    sp=np.linspace(-2*st,2*st,int(8*st*dt*FS)+1); of=np.linspace(-.01,.01,9)
    def train(j0): # best over spacing and first delay: fixed phase, free phase
        idx=j0+np.round(dt*((1+sp[:,None,None])*(1+of[None,:,None]+k)) *FS).astype(int); z=(Y[idx%len(Y)]*a).sum(-1)/sig; return z.real.max(),abs(z).max()
    on=train(0); T_=len(Y)/FS; j=[]; tm=float(np.mean([p['t_'+d]-D[d][1] for d in D]))
    while len(j)<NBG:
        s=rg.uniform(10,T_-30-10*dt); 
        if abs(s-tm)>12 and s+11*dt<T_-6 and not(s-tm<0 and s-tm>-12*dt-2): j.append(int((s-tm)*FS))
    b=np.array([train(q) for q in j]); inj=np.array([(b[i%NBG,0],) for i in range(NBG)])
    # injected claim: at the true spacing the filter gains +sig (fixed phase); distribution of max >= sig + N(0,1)
    miss=np.mean(sig+rg.normal(size=200000)<=on[0]); miss2=np.mean(abs(sig+rg.normal(size=200000)+1j*rg.normal(size=200000))<=on[1])
    print('%-18s loudness of the 2016 train %.1f | found: fixed phase %.2f (noise median %.2f, p %.2f), free phase %.2f (noise %.2f, p %.2f) | chance to find so little if the train were there: %.1e / %.1e'%(n,sig,on[0],np.median(b[:,0]),np.mean(b[:,0]>=on[0]),on[1],np.median(b[:,1]),np.mean(b[:,1]>=on[1]),miss,miss2),flush=True)
for n in ('GW150914','GW250114_082203','GW250207_115645','GW230814_230901','GW240920_124024'): run(n)
print('RESULT 2016')
