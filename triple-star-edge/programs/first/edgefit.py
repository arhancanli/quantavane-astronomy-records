"""Edge of the triples: maximum likelihood fit of the point where the density of x=log10(R/R_F) drops, with false solutions spread as the shuffled sample.
density(x) = (1-f) * [exp(a u + b u^2) for u=x-xe >0, else 0]/norm  (*) gauss(s_i)  + f * shuffled density (smoothed). Window x in [-1,0.9]."""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import *
from scipy.optimize import minimize
LO,HI=-1.,.9; gx=np.arange(LO-.6,HI+.6,.005)
def kde(xs,h=.06):
    H=np.histogram(xs,np.r_[gx-.0025,gx[-1]+.0025])[0].astype(float); k=np.exp(-.5*(np.arange(-60,61)*.005/h)**2); d=np.convolve(H,k/k.sum(),'same'); return d
class Fit:
    def __init__(s,x,sig,shuf):
        m=(x>LO)&(x<HI); s.x,s.s=x[m],np.maximum(sig[m],.01); s.n=m.sum(); w=(gx>=LO)&(gx<=HI); b=kde(shuf); b=b/(b[w].sum()*.005); s.b=np.interp(s.x,gx,b); s.w=w
        # gauss kernel of each star on the grid, normalised over window by the model's own integral of the folded density
        s.K=np.exp(-.5*((s.x[:,None]-gx[None,:])/s.s[:,None])**2)/(s.s[:,None]*2.5066)*.005
        from scipy.special import erf
        c=lambda z:.5*(1+erf(z/1.4142)); s.N=c((HI-gx[None,:])/s.s[:,None])-c((LO-gx[None,:])/s.s[:,None])
    def nll(s,p,free=True):
        xe,a,b,lf=p; f_=1/(1+np.exp(-lf)); u=gx-xe; d=np.where(u>0,np.exp(np.clip(a*u+b*u*u,-50,50)),0.); fr=np.clip(u/.005+.5,0,1); d=np.where(u>0,d,1.)*fr
        num=s.K@d; den=s.N@(d*.005); return -np.sum(np.log((1-f_)*num/den+f_*s.b+1e-300))
    def fit(s,starts=(-.35,-.2,-.1,0.,.1,.25)):
        best=None
        for x0 in starts:
            r=minimize(s.nll,(x0,2.,-1.,-3.),method='Nelder-Mead',options=dict(maxiter=900,xatol=1e-3,fatol=1e-2,initial_simplex=np.array([[x0,2,-1,-3],[x0+.08,2,-1,-3],[x0,4,-1,-3],[x0,2,1,-3],[x0,2,-1,-1.5]])))
            if best is None or r.fun<best.fun: best=r
        s.r=best; return best
    def noedge(s):
        r=minimize(lambda q:s.nll((LO-.5,q[0],q[1],-12)),(1.,0.),method='Nelder-Mead'); s.r0=r; return r
    def prof(s):
        g=np.arange(s.r.x[0]-.16,s.r.x[0]+.161,.02); p0=s.r.x[1:]; o=[]
        for x in g: r=minimize(lambda q:s.nll((x,*q)),p0,method='Nelder-Mead',options=dict(maxiter=300,xatol=1e-2,fatol=1e-2)); o.append(r.fun)
        o=np.array(o)-min(o); k=g[o<.5]; return (k.min()-.01,k.max()+.01) if len(k) else (np.nan,np.nan)
def shuffle(P1,e1,P2,e2,cls,rng,k=40,name='MA01',q=.4,qi=.6,Pmin=10.):
    X=[];EO=[]
    for c in set(cls):
        i=np.where(cls==c)[0]
        for _ in range(k):
            j=rng.permutation(i); R=P2[j]/P1[i]; ok=(R>2)&(P2[j]>Pmin); X.append(np.log10(R[ok]/Rcrit(name,e2[j][ok],e1[i][ok],q,qi))); EO.append(e2[j][ok])
    return np.concatenate(X),np.concatenate(EO)
def load(gold='1'):
    R=[r for r in rows(L+'data/G.csv') if r['gold'] in gold]; g=lambda k:np.array([f(r[k]) for r in R]); return R,g
if __name__=="__main__":
    rng=np.random.default_rng(3); R,g=load(); cls=np.array([r['type'] for r in R]); P1,e1,P2,e2=g('Pin'),g('ein'),g('Pout'),g('eout')
    for nm in ('MA01','V22','EK95'):
        x,s=g('x_'+nm),g('s_'+nm); sh,se=shuffle(P1,e1,P2,e2,cls,rng,name=nm); k=40.
        F0=Fit(x,s,sh); r=F0.fit(); n0=F0.noedge(); lo,hi=F0.prof(); fr=1/(1+np.exp(-r.x[3])); print('%s all n=%d edge x0=%.3f [%.3f,%.3f] false share %.3f gain over no edge %.1f | below -0.232: seen %d shuffled %.1f; -0.232..0: %d vs %.1f; 0..0.2 %d vs %.1f; 0.2..0.5 %d vs %.1f; >0.5 %d vs %.1f'%(nm,F0.n,r.x[0],lo,hi,fr,n0.fun-r.fun,(x<-.232).sum(),(sh<-.232).sum()/k,((x>=-.232)&(x<0)).sum(),((sh>=-.232)&(sh<0)).sum()/k,((x>=0)&(x<.2)).sum(),((sh>=0)&(sh<.2)).sum()/k,((x>=.2)&(x<.5)).sum(),((sh>=.2)&(sh<.5)).sum()/k,(x>=.5).sum(),(sh>=.5).sum()/k),flush=True)
        for a,b in ((0,.15),(.15,.3),(.3,.5),(.5,.7),(.7,.95)):
            m=(e2>=a)&(e2<b); ms=(se>=a)&(se<b)
            if m.sum()<15: print('  e_out',a,b,'n',m.sum(),'too few'); continue
            Fb=Fit(x[m],s[m],sh[ms]); r=Fb.fit(); n0=Fb.noedge(); lo,hi=Fb.prof(); print('  e_out %.2f-%.2f n=%d (window %d) x0=%.3f [%.3f,%.3f] f=%.3f gain %.1f  below 0: %d vs %.1f shuffled'%(a,b,m.sum(),Fb.n,r.x[0],lo,hi,1/(1+np.exp(-r.x[3])),n0.fun-r.fun,(x[m]<0).sum(),(sh[ms]<0).sum()/k),flush=True)
