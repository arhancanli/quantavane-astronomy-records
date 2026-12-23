"""own edge fit: truncated-data likelihood of log R given outer orbit. density g(u=log10 P_in) smooth (exp cubic) times wall S; Gaia's own cuts built in"""
import sys; sys.path.insert(0,sys.argv[1]); from ck2_lib import *
from scipy.optimize import minimize
from scipy.stats import norm
T=sample(); T['x']=np.log10(T['R']/MA01(T['eo'],T['ei'],T['q']))
U=np.linspace(-.3,3.6,240)   # log10 P_in grid
def fit(k,wall='ma',freq=False,verbose=0,x=None,Rmin=1.3,fixw=None,boot=None):
    j=np.where(k)[0]; j=j if boot is None else boot.choice(j,len(j)); u=np.log10(T['Pi'][j]) if x is None else x[j]; Po=T['Po'][j]; eo=T['eo'][j]; q=T['q'][j]; ei=T['ei'][j]
    lo=np.log10(Po); s=T['eeo'][j]*(.6/(1+eo)+1.8/(1-eo))/2.3026; sr=T['ePo'][j]/Po/2.303
    if x is not None: pass
    # hard processing limits known: ratio>1/0.8 (filter2), and the strict frequency rule
    lr=np.log10(1/.8) if not freq else np.maximum(np.log10(1/.8),np.log10(1+.0015*Po)); H=(lo[:,None]-U[None,:])>np.atleast_1d(lr)[:,None] if np.ndim(lr) else (lo[:,None]-U[None,:])>lr
    def Rlog(p):   # log10 of the wall in period ratio per star
        if wall=='ma': return np.log10(MA01(eo,ei,q))+p[0]
        if wall=='v22': return np.log10(V22(eo,np.minimum(ei,.8),q))+p[0]
        if wall=='ek': return np.log10(EK95(eo,np.minimum(ei,.8),q,T['qin'][j]))+p[0]
        if wall=='const': return np.full(len(j),p[0])
        if wall=='freq': return np.log10(1+10**p[0]*Po)        # a cut in frequency difference
        if wall=='gen': return p[0]-p[4]*np.log10(1-eo)+.6*np.log10(1+T['ei'][j]*0)
        if wall=='gen2': return p[0]-p[4]*np.log10(1-eo)+p[5]*np.log10(1+np.minimum(ei,.8))
    def nll(p):
        if wall=='none': W=np.ones((len(j),len(U))); Wi=np.ones(len(j))
        else:
            L=Rlog(p); w=np.hypot(np.hypot(10**np.clip(p[1],-3,0),s if wall not in('const','freq') else 0),sr); fl=1/(1+np.exp(-np.clip(p[2],-12,4)))
            W=fl+(1-fl)*norm.cdf((lo[:,None]-U[None,:]-L[:,None])/w[:,None]); Wi=fl+(1-fl)*norm.cdf((lo-u-L)/w)
        n=NP; a=p[n:]; c=lambda v:(a[0]*(v-1.7)+a[1]*(v-1.7)**2+a[2]*(v-1.7)**3+a[3]*(v-1.7)**4); G=np.exp(np.clip(c(U),-50,50)); Z=(G*W*H).sum(1)*(U[1]-U[0]); return -(c(u)+np.log(np.maximum(Wi,1e-12))-np.log(Z)).sum()+.002*(a**2).sum()
    NP={'none':0,'gen':5,'gen2':6}.get(wall,4); st={'ma':[-.03],'v22':[.08],'ek':[.06],'const':[.8],'freq':[-2.5],'gen':[.65],'gen2':[.6]}.get(wall,[0]); best=None
    for w0 in((-1.7,-1.),(-1.2,-4)) if NP else((0,0),):
      for sh in(0,.1) if NP else(0,):
        p0=np.r_[([st[0]+sh,w0[0],w0[1],0]+([2.] if NP>4 else [])+([.6] if NP>5 else [])) if NP else [],[0,-1,0,0]]
        r=minimize(nll,p0,method='BFGS',options=dict(maxiter=300)); r=minimize(nll,r.x,method='Nelder-Mead',options=dict(maxiter=2500,xatol=1e-4,fatol=1e-3))
        if best is None or r.fun<best.fun: best=r
    return best
if __name__=='__main__':
    for lab,kw,fr in(('8 sig strict',dict(a_sig=8,strict=1),True),('5 sig strict',dict(strict=1),True),('8 sig all, no strict flag',dict(a_sig=8),False)):
        k=pick(T,**kw); k&=T['eo']<.9; n0=fit(k,'none',fr).fun; print('==',lab,'n',k.sum(),flush=True)
        for w in('ma','v22','ek','const','freq','gen','gen2'):
            r=fit(k,w,fr); print('  %-6s gain %.1f  par'%(w,n0-r.fun),r.x[:6 if w=='gen2' else 5 if w=='gen' else 3].round(3),'width %.3f false %.3f'%(10**r.x[1],1/(1+np.exp(-r.x[2]))),flush=True)
