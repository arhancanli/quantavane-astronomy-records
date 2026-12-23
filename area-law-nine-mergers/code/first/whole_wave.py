# whole_wave.py: the second reading named in the rule; samples of the first program of the earlier note (IMRPhenomXAS, frequency domain); nothing imported from program 1. whole_wave.py inj | open
import sys,os,glob,json; os.environ.setdefault('XLA_FLAGS','--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1')
import numpy as np; H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R=os.environ.get('AREA_EARLIER',H+'/ringdown'); sys.path[:0]=[R+'/data/pkg/x']
import jax; jax.config.update('jax_enable_x64',True); import jax.numpy as jnp
from ripplegw.waveforms.cbc.IMRPhenomX.IMRPhenomX_utils import get_cutoff_fMs
from scipy.special import ndtri
N9='GW250331_013448 GW250813_021200 GW251116_232221 GW250727_180329 GW251105_125919 GW250904_102208 GW251117_213833 GW250727_200148 GW250904_033307'.split()
RD=jax.jit(jax.vmap(lambda a,b,c,d: jnp.array(get_cutoff_fMs(a,b,c,d)[:2]))); y=np.linspace(-1.5,1.5,301)
FQ=lambda j:1.5251-1.1568*(1-j)**.1292; QQ=lambda j:.7+1.4187*(1-j)**-.499       # Berti, Cardoso, Will 2006 (l=m=2, n=0)
J=np.linspace(0,.985,2000); dlnQ=np.gradient(np.log(QQ(J)),J); half=lambda a:(1+np.sqrt(1-a*a))/2
def ratio(s,lvk=False):
    Mc,q,c1,c2,df,dt=s.T.astype(float); m1=Mc*(1+q)**.2/q**.6; m2=m1*q; M=m1+m2; fr,fd=np.array(RD(m1,m2,c1,c2)).T; f=fr/M*(1+df); Q=fr/(2*fd)*(1+df)*(1+dt)     # f x mass; Q=pi f tau
    ok=(Q>QQ(0.))&(Q<QQ(.98)); j=np.interp(Q,QQ(J),J); mf=FQ(j)/(2*np.pi*f)
    Af=mf**2*half(j); x=np.abs((c1+q*c2)/(1+q)); A0=(m1**2+m2**2)*half(x); w=np.where(ok,1/((1+df)*(1+dt)*np.interp(j,J,dlnQ)),0); w=np.minimum(w,np.quantile(w[ok],.999)); ratio.j=j; return np.log(Af/A0),w,ok
def like(s):
    r,w,ok=ratio(s); r=r[ok]; w=w[ok]/w[ok].sum(); o=np.argsort(r); c=np.cumsum(w[o]); q=np.interp([.16,.84],c,r[o]); h=.9*min((q[1]-q[0])/2,.5)*(1/(w**2).sum())**-.2*1.2; g=np.histogram(r,bins=np.r_[y-.005,y[-1]+.005],weights=w)[0]; k=np.exp(-.5*((y[:,None]-y[None])/h)**2); return np.log(k@g+1e-7*k.sum(0).max()*g.max()),ok.mean()
from scipy.ndimage import gaussian_filter
Y2=np.linspace(-1.5,1.5,61); X2=np.linspace(0,.98,50)
def like2(s):
    # one event on the plane (y, final spin), as program 1 after its amendment 2: weighted histogram, smoothed, edges reflected, floor at exp(-12)
    r,w,ok=ratio(s); j=ratio.j[ok]; r=r[ok]; w=w[ok]/w[ok].sum(); ne=1/(w**2).sum(); sd=lambda x:(lambda q:min((q[1]-q[0])/2,.5))(np.interp([.16,.84],np.cumsum(w[np.argsort(x)]),np.sort(x))); g=np.histogram2d(r,j,bins=[np.r_[Y2-.025,1.525],np.r_[X2-.01,.99]],weights=w)[0]
    g=gaussian_filter(g,[max(1,.8*sd(r)*ne**(-1/6)/.05),max(1,.8*sd(j)*ne**(-1/6)/.02)],mode='nearest',truncate=6); g/=g.max(); return np.log(g+np.exp(-12.))
def marg(J2): m=J2.max(); return np.interp(y,Y2,np.log(np.exp(J2-m).sum(1)+1e-300))
def zl(J2): return float(np.sqrt(max(0,2*(J2.max()-J2[Y2<=1e-9].max()))))
def summ(L): p=np.exp(L-L.max()); c=np.cumsum(p)-p/2; c/=p.sum(); return np.r_[np.interp([.05,.5,.95],c,y),np.interp(0,y,c)]
def true(p): 
    Mc,q,c1,c2=p[:4]; m1=Mc*(1+q)**.2/q**.6; m2=m1*q; return float(ratio(np.array([[Mc,q,c1,c2,0,0.]]))[0][0]+np.log((m1**2+m2**2)*half(abs((c1+q*c2)/(1+q)))/(m1**2*half(abs(c1))+m2**2*half(abs(c2)))))
def inj(tag):
    S={};T={};S2={}; inj.S2=S2
    for n in N9:
        for fn in sorted(glob.glob(f'{R}/data/inj/{tag}_{n}_*.npz')): z=np.load(fn); S.setdefault(n,[]).append(like(z['s'])[0]); S2.setdefault(n,[]).append(like2(z['s'])); T.setdefault(n,[]).append(true(z['p']))
    return S,T
def cats(S,N=4000): r=np.random.default_rng(1); return np.array([summ(l) for l in sum(np.array(S[n])[r.integers(0,len(S[n]),N)] for n in S)])
if __name__=='__main__':
    for tag in ('gr','grm'):
        S,T=inj(tag); q=np.array([summ(l) for n in S for l in S[n]]); t=np.array([a for n in T for a in T[n]]); c=cats(S); print(f'{tag}: {len(t)} relativity signals, true y {t.mean():+.2f}; 90% interval holds the truth in {np.mean((q[:,0]<=t)&(t<=q[:,2])):.2f}; mean error of single medians {np.mean(q[:,1]-t):+.3f}; nine together median {c[:,1].mean():+.3f}, scatter {c[:,1].std()*np.sqrt(12/11):.3f}, lean {c[:,1].mean()-t.mean():+.3f}, typical chance of y<0 {np.median(c[:,3]):.1e} = {-ndtri(np.median(c[:,3])):.2f} sigma')
        r=np.random.default_rng(2); C2=[]
        for _ in range(1500): j=sum(inj.S2[n][r.integers(len(inj.S2[n]))] for n in N9); C2.append([*summ(marg(j)),zl(j)])
        C2=np.array(C2); print(f'   common spin (main): median {C2[:,1].mean():+.3f}, scatter {C2[:,1].std()*np.sqrt(12/11):.3f}, typical chance of y<0 {np.median(C2[:,3]):.1e} = {-ndtri(np.median(C2[:,3])):.2f} sigma, z_L {np.median(C2[:,4]):.2f}')
        if tag=='gr': K2=C2; t0=t.mean()
        if tag=='gr': lean,sc=c[:,1].mean()-t.mean(),c[:,1].std()*np.sqrt(12/11); C=c
    Z=np.load(R+'/data/first_program_events.npz'); f=lambda v:'y %+.3f [%+.3f, %+.3f] change %+.0f%% [%+.0f, %+.0f] chance of shrinking %.2e (%.2f sigma)'%(v[1],v[0],v[2],*(100*np.expm1(v[[1,0,2]])),v[3],-ndtri(v[3])); print('GW250114',f(summ(like(Z['GW250114_082203'])[0])))
    if sys.argv[1]=='open' and os.path.exists(H+'/data/OPEN'):
        L={n:like(Z[n]) for n in N9}; out={}
        for n in N9: v=summ(L[n][0]); out[n]=v.tolist(); print(n,f(v),'Kerr share %.2f'%L[n][1])
        j=summ(sum(L[n][0] for n in N9)); out['joint']=j.tolist(); out['lean']=lean; out['scatter']=sc; print('NINE TOGETHER',f(j),'| corrected y %+.3f +- %.3f'%(j[1]-lean,sc),'| share of relativity catalogues as low %.2f'%np.mean(C[:,1]<=j[1])); print('leave one out',{n[2:]:[round(float(a),3) for a in summ(sum(L[m][0] for m in N9 if m!=n))[[1,3]]] for n in N9}); print('without the two odd ones',f(summ(sum(L[m][0] for m in N9 if m not in (N9[0],N9[3]))))); q2=sum(like2(Z[n]) for n in N9); v2=summ(marg(q2)); l2=K2[:,1].mean()-t0; print('NINE TOGETHER, common spin (main)',f(v2),'z_L %.2f'%zl(q2),'| corrected y %+.3f +- %.3f'%(v2[1]-l2,K2[:,1].std()*np.sqrt(12/11)),'| share of relativity catalogues as low %.2f'%np.mean(K2[:,1]<=v2[1])); out['common']=[*v2.tolist(),zl(q2)]; out['lean2']=l2; json.dump(out,open(H+'/data/prog2.json','w'))
        # adversary: how many Mf etc.
