# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# slope of the sensitivity with chi_eff, done properly: spin size from its draw density (half bell of width 0.5), tilt from its draw density (two roots), right combination picked by the stored chi_eff
import sys; from pop import *
a=np.load(W_+'inj.npz'); x=a['x']; c={k:x[:,i] for i,k in enumerate(a['cols'])}; F=np.stack([c[k] for k in a['cols'] if k.endswith('far')]); F=np.where(F>=0,F,np.inf).min(0); k=(F<=1)&(c['mass1_source']>25)&(c['mass1_source']<90); d={n:v[k] for n,v in c.items()}
A=[np.sqrt(np.clip(-np.log(np.exp(d[f'lnpdraw_spin{i}_magnitude'])/1.6717)/2,0,1)) for i in(1,2)]; q=d['mass2_source']/d['mass1_source']; C=np.linspace(-1,1,20001); T=[np.exp(d[f'lnpdraw_spin{i}_polar_angle']) for i in(1,2)]; best=None
for mu in(1.,):
    for s in np.arange(1.8,2.4,.02):
        g=np.exp(-.5*((C-mu)/s)**2); g/=np.trapezoid(g,C); t=np.sqrt(1-C*C)*g; j=t.argmax()
        if best is None or abs(t[j]-max(T[0].max(),T[1].max()))<best[0]: best=(abs(t[j]-max(T[0].max(),T[1].max())),mu,s,g,t,j)
_,mu,s,g,t,j=best; print('tilt draw: bell at cos=%.1f width %.2f, largest density %.4f (file %.4f)'%(mu,s,t[j],T[0].max())); lo=[np.interp(v,t[:j+1],C[:j+1]) for v in T]; hi=[np.interp(v,t[j:][::-1],C[j:][::-1]) for v in T]
R=np.stack([(A[0]*u+q*A[1]*v)/(1+q)-d['chi_eff'] for u in(lo[0],hi[0]) for v in(lo[1],hi[1])]); b=abs(R).argmin(0); r=abs(R).min(0); print('stored chi_eff rebuilt: median miss %.4f, 90 per cent within %.4f'%(np.median(r),np.percentile(r,90))); c1=np.where(b<2,lo[0],hi[0]); c2=np.where(b%2==0,lo[1],hi[1]); ok=r<.01
dl=lambda c_:np.interp(c_,C,g); w=d['weights']*np.interp(d['z'],ZZ,DV)*(1+d['z'])**2.1*np.exp(-(d['lnpdraw_mass1_source']+d['lnpdraw_mass2_source_GIVEN_mass1_source']+d['lnpdraw_z']))*d['mass1_source']**-3.
ww=w/np.exp(d['lnpdraw_spin1_magnitude']+d['lnpdraw_spin2_magnitude'])*(.5/dl(c1))*(.5/dl(c2)); rng=np.random.default_rng(1); u=rng.uniform(0,1,(2,2000000))*rng.uniform(-1,1,(2,2000000)); e=np.linspace(-.5,.5,11); m=(e[1:]+e[:-1])/2
for a0,a1 in((25,90),(25,44),(44,90)):
    z=ok&(d['mass1_source']>=a0)&(d['mass1_source']<a1); qm=np.average(q[z],weights=ww[z]); h=np.histogram(d['chi_eff'][z],e,weights=ww[z])[0]; h2=np.histogram(d['chi_eff'][z],e,weights=ww[z]**2)[0]; h0=np.histogram((u[0]+qm*u[1])/(1+qm),e)[0]; y=np.log(h/h0); sd=np.sqrt(h2)/h; p,cv=np.polyfit(m,y,1,w=1/sd,cov='unscaled'); print('m1 %d to %d: n %d slope of ln sensitivity with chi_eff %.2f +- %.2f'%(a0,a1,z.sum(),p[0],np.sqrt(cv[0,0])))
