"""Which law of e_out does nature follow? p(log R | e_out) = edge at log R_F(e) + x0, smooth above, false share as shuffled. All 399 stars, full range, so the likelihoods of different laws can be compared.
Then controls: C4 (edges cut into the shuffled sample are found; an uncut one shows none), halves, bootstrap."""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import edgefit as E
E.LO,E.HI=-1.6,3.0; E.gx=np=None
import numpy as np; E.gx=np.arange(E.LO-.6,E.HI+.6,.01); E.np=np
def kde(xs,h=.06): H=np.histogram(xs,np.r_[E.gx-.005,E.gx[-1]+.005])[0].astype(float); k=np.exp(-.5*(np.arange(-30,31)*.01/h)**2); return np.convolve(H,k/k.sum(),'same')
E.kde=kde
class Fit(E.Fit):
    def __init__(s,x,sig,shuf):
        from scipy.special import erf
        gx=E.gx; s.x,s.s=x,np.maximum(sig,.012); s.n=len(x); b=kde(shuf); b=b/(b.sum()*.01); s.b=np.interp(x,gx,b); s.K=np.exp(-.5*((x[:,None]-gx[None,:])/s.s[:,None])**2)/(s.s[:,None]*2.5066)*.01
    def nll(s,p):
        xe,a,b,lf=p; f_=1/(1+np.exp(-lf)); u=E.gx-xe; fr=np.clip(u/.01+.5,0,1); d=np.exp(np.clip(a*u+b*u*u,-60,60))*fr; d=np.where(fr>0,d,0.); return -np.sum(np.log((1-f_)*(s.K@d)/(d.sum()*.01)+f_*s.b+1e-300))
    def noedge(s):
        from scipy.optimize import minimize
        r=min((minimize(lambda q:s.nll((-2.1,q[0],q[1],q[2])),(a,-1.5,-4.),method='Nelder-Mead',options=dict(maxiter=600)) for a in (4.,7.)),key=lambda r:r.fun); return r
from lib import *
import fitA as FA
S0=(-.15,-.05,.02,.1)
def go(x,s,sh,starts=S0): F=Fit(x,s,sh); return F,F.fit(starts=starts)
if __name__=='__main__':
    P1,e1,P2,e2,see=FA.P1,FA.e1,FA.P2,FA.e2,FA.see; n=len(P1); cls=FA.cls; sR=np.hypot(.004,0*P1); rng=np.random.default_rng(5); res={}
    print('n',n)
    for nm in ('MA01','V22','EK95'):
        x,s=FA.g('x_'+nm),FA.g('s_'+nm); sh,_=E.shuffle(P1,e1,P2,e2,cls,rng,name=nm,Pmin=0.); F,r=go(x,s,sh); n0=F.noedge(); res[nm]=(F,r); print(nm,'-lnL %.1f x0 %.3f false %.3f gain over smooth fall %.1f'%(r.fun,r.x[0],1/(1+np.exp(-r.x[3])),n0.fun-r.fun),flush=True)
    j=np.concatenate([rng.permutation(n) for _ in range(40)]); ii=np.tile(np.arange(n),40); Rs=P2[j]/P1[ii]; es=e2[j]; ok=Rs>1.5; best=[]
    for al in (0.,.6,1.,1.4,1.8,2.2,2.6,3.,3.5,4.):
        x=np.log10(P2/P1)+al*np.log10(1-e2)-.7; s=np.hypot(.005,al*see/(1-e2)/2.3026); sh=np.log10(Rs[ok])+al*np.log10(1-es[ok])-.7; F,r=go(x,s,sh); best.append((r.fun,al,r.x[0]+.7)); print('own law (1-e)^-%.1f -lnL %.1f  C=%.2f false %.3f'%(al,r.fun,10**(r.x[0]+.7),1/(1+np.exp(-r.x[3]))),flush=True)
    # bootstrap of x0 (MA01), halves
    x,s=FA.g('x_MA01'),FA.g('s_MA01'); sh,_=E.shuffle(P1,e1,P2,e2,cls,rng,name='MA01',Pmin=0.); b=[]
    for _ in range(60): i=rng.integers(0,n,n); b.append(go(x[i],s[i],sh,(-.04,))[1].x[0])
    print('bootstrap x0 MA01 %.3f +- %.3f  [%.3f %.3f]'%(np.mean(b),np.std(b),*np.percentile(b,[16,84])),flush=True)
    G=FA.g; snr=np.minimum(G('sa1'),G('sa2'))
    for nm,v in (('P_in',P1),('signal',snr),('P_out',P2),('parallax',G('plx'))):
        md=np.median(v)
        for t,m in (('low',v<=md),('high',v>md)): F,r=go(x[m],s[m],sh,(-.1,-.03,.04)); print('half %s %s (median %.3g): x0 %.3f false %.3f'%(nm,t,md,r.x[0],1/(1+np.exp(-r.x[3]))),flush=True)
    # C4
    pool,pe=E.shuffle(P1,e1,P2,e2,cls,rng,k=5,name='MA01',Pmin=0.)
    for cut in (None,-.15,0.,.15):
        q=[]
        for t in range(6):
            i=rng.permutation(len(pool)); y=pool[i]; 
            if cut is not None: keep=(y>cut)|(rng.random(len(y))<.05); y=y[keep]
            y=y[:n]; sg=s[rng.integers(0,n,n)]; y=y+sg*rng.standard_normal(n); F,r=go(y,sg,sh); g_=F.noedge().fun-r.fun; q.append((r.x[0],g_))
        q=np.array(q); print('control cut at',cut,'found x0',np.round(q[:,0],3),'gain',np.round(q[:,1],1),flush=True)
    print('RESULT done')
