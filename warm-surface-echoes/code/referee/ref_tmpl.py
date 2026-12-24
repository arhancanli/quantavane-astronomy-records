# How wrong may the template be? Overlap and loudness of the first echo of GW250114 (and two more) under changed assumptions. Quiet-time PSD, own barrier.
import sys; sys.argv=['x','none']; exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'ref_echo.py')).read().split("if __name__=='__main__'")[0])
def psd(n):
    e=EV[n]; o={}
    for d,(x,t0) in strain(n).items():
        m=8*4096; w=hann(m,False); P=[]
        for i in range(0,len(x)-m+1,m//2):
            s=x[i:i+m]
            if abs(t0+(i+m/2)/4096-e['gps'])<10 or not np.isfinite(s).all() or s.std()==0: continue
            P.append(np.abs(np.fft.rfft((s-s.mean())*w))[:8193]**2)
        o[d]=np.median(P,0)/np.log(2)*2/(4096*(w**2).sum())
    return o
f=np.arange(8193)/8.; bd=(f>=20)&(f<=900)
def ip(a,b,S): return 4*np.sum(np.where(bd,a*b.conj()/S,0))/8
def ov(a,b,S,lim=None): # overlap maximised over time (and phase); lim: allowed shift in s
    c=np.fft.ifft(np.r_[4*np.where(bd,a*b.conj()/S,0),np.zeros(8*8192-8193)])*8192; c=abs(c); t=np.fft.fftfreq(len(c),1/len(c))/8192
    if lim: c=np.where(abs(t)<=lim,c,0)
    k=c.argmax(); return c[k]/np.sqrt(ip(a,a,S).real*ip(b,b,S).real),t[k]*1e3
def cutw(h,M,t0,T=8.): # keep the wave after t0 (units of M) from its peak
    n=16384; x=np.fft.irfft(h*np.exp(-2j*np.pi*f*T/2),n)*n; t=np.arange(n)*T/n-T/2; an=np.abs(np.fft.ifft(np.r_[2*h*np.exp(-2j*np.pi*f*T/2),np.zeros(n-8193)])*n); pk=t[an.argmax()]; m=M*G
    return np.fft.rfft(x*.5*(1+np.tanh((t-pk-t0*m)/(2*m))))/n*np.exp(2j*np.pi*f*T/2)
for n in ('GW250114_082203','GW240920_124024','GW231226_101520'):
    p=np.load(O+n+'.npz'); a,M,m1,m2,chi=[float(p[k]) for k in ('a','Mf','m1','m2','chi')]; S=psd(n)[('L1')]; h=wave(m1,m2,chi,f); s0=ip(h,h,S).real; k0=kern(a,M,f,1); e0=h*k0; r0=np.sqrt(ip(e0,e0,S).real/s0); snr=float(p['snr']); fc=ip(e0,e0*f,S).real/ip(e0,e0,S).real; dt=delay(a,M)
    fr=np.cumsum(np.where(bd,abs(e0)**2/S,0)); fr/=fr[-1]; print('== %s: echo/merger loudness %.3f, band 5-95%%: %.0f-%.0f Hz, centre %.0f'%(n,r0,f[np.searchsorted(fr,.05)],f[np.searchsorted(fr,.95)],fc))
    def rep(tag,x,hh=None,win=None):
        s=ip(hh,hh,S).real if hh is not None else s0; l=np.sqrt(ip(x,x,S).real/s)/r0; m,t=ov(x,e0,S,win); print('  %-46s loudness x %.3f  overlap %.3f at %+.1f ms -> seen size x %.2f'%(tag,l,m,t,l*m))
    rep('barrier phase on',h*kern(a,M,f,1,True)); rep('other sign of the wall phase',h*kern(a,M,f,-1)); rep('no wall phase, no barrier (2301.00025 kernel)',h*np.abs(k0)/np.maximum(np.abs(kern(a,M,f,1,flat=True)),1e-6))
    for da,dM in ((.02,0),(-.02,0),(.05,0),(-.05,0),(0,2),(0,-2)): rep('true spin %+.2f mass %+.0f'%(da,dM),h*kern(a+da,M+dM,f,1,True))
    for t0 in (-20,-10,0,10): c=cutw(h,m1+m2,t0); rep('only the wave after %+d M from the peak'%t0,c*kern(a,M,f,1,True))
    for nm,ap in (('IMRPhenomD',ls.IMRPhenomD),('IMRPhenomT',ls.IMRPhenomT),('SEOBNRv4_ROM',getattr(ls,'SEOBNRv4_ROM',None)),('NRSur7dq4',None)):
        try: x=wave(m1,m2,chi,f,ap); rep(nm+' as the merger',x*kern(a,M,f,1,True),x)
        except Exception as q: print('  ',nm,'not available',str(q)[:50])
    # temperature / reflectivity shape: wall exp(-|k|/T) with other T
    for q in (.5,2): 
        w=2*np.pi*f*M*G; rp=1+np.sqrt(1-a*a); k=w-a/rp; TH=(rp-1)/(4*np.pi*rp); rep('surface %.1f times as warm'%q,h*k0*np.exp(-abs(k)/(2*TH)*(1/q-1)))
print('RESULT templates done')
