"""edge position with the sharpness fixed to the numerical one, bootstrap, bins, variants"""
import sys; sys.path.insert(0,sys.argv[1]); from ck2_edge import *
W=.025
def pos(k,wall,fr,boot=None):
    """profile over x0 with fixed width: density params refitted on a coarse grid of x0"""
    j=np.where(k)[0]; j=j if boot is None else boot.choice(j,len(j)); u=np.log10(T['Pi'][j]); Po=T['Po'][j]; eo=T['eo'][j]; ei=np.minimum(T['ei'][j],.8); q=T['q'][j]; lo=np.log10(Po); lim={'ma':MA01(eo,ei,q),'v22':V22(eo,ei,q),'ek':EK95(eo,ei,q,T['qin'][j])}[wall]; L=np.log10(lim)
    s=T['eeo'][j]*(.6/(1+eo)+1.8/(1-eo))/2.3026; w=np.sqrt(W**2+s**2+(T['ePo'][j]/Po/2.303)**2); lr=np.log10(1.25) if not fr else np.maximum(np.log10(1.25),np.log10(1+.0015*Po)); H=(lo[:,None]-U[None,:])>(np.ones(len(j))*lr)[:,None]; bas=lambda v: np.array([(v-1.7),(v-1.7)**2,(v-1.7)**3,(v-1.7)**4]); BU,Bu=bas(U),bas(u); du=U[1]-U[0]
    def f_(x0,a,fl): 
        S=fl+(1-fl)*norm.cdf((lo[:,None]-U[None,:]-L[:,None]-x0)/w[:,None]); s1=fl+(1-fl)*norm.cdf((lo-u-L-x0)/w); G=np.exp(np.clip(a@BU,-50,50)); Z=(G*S*H).sum(1)*du; return -(a@Bu+np.log(np.maximum(s1,1e-13))-np.log(Z)).sum()+.002*(a**2).sum()
    g=lambda p: f_(p[0],p[2:],1/(1+np.exp(-np.clip(p[1],-9,2)))); best=None
    for x0 in((-.08,0.,.06) if wall=='ma' else (0.,.08,.15)):
        r=minimize(g,np.r_[x0,-4.5,0,-1,0,0],method='Nelder-Mead',options=dict(maxiter=1600,xatol=1e-4,fatol=1e-2))
        if best is None or r.fun<best.fun: best=r
    return best.x[0],best.fun,1/(1+np.exp(-best.x[1]))
if __name__=='__main__':
    base_=pick(T,a_sig=8,strict=1)&(T['eo']<.9); rng=np.random.default_rng(int(sys.argv[3]) if len(sys.argv)>3 else 0)
    if sys.argv[2]=='main':
        for lab,k,fr in (('8 sig strict',base_,True),('5 sig strict',pick(T,strict=1)&(T['eo']<.9),True),('8 sig strict Po<1500',base_&(T['Po']<1500),True),('8 sig strict Pi>30',base_&(T['Pi']>30),True),('8 sig strict Pi<30',base_&(T['Pi']<30),True),('8 sig all quality',pick(T,a_sig=8)&(T['eo']<.9),False),('tilt<40 possible',base_&(T['Jmin']<40),True)):
            a=[pos(k,w,fr) for w in('ma','v22','ek')]; print(lab,'n',k.sum(),' '.join('%s %.3f (-lnL %.1f, false %.3f)'%(w,x[0],x[1],x[2]) for w,x in zip(('ma','v22','ek'),a)),flush=True)
        for a,b in((0,.1),(.1,.2),(.2,.3),(.3,.5),(.5,.9)):
            k=base_&(T['eo']>=a)&(T['eo']<b); x=pos(k,'ma',True); y=pos(k,'v22',True); print('  eo %.1f-%.1f n %d MA01 %.3f V22 %.3f'%(a,b,k.sum(),x[0],y[0]),flush=True)
    else:
        B=np.array([[pos(base_,w,True,np.random.default_rng(1000+n))[0] for w in('ma','v22','ek')] for n in range(40)]); print('bootstrap 40: ma %.3f+-%.3f v22 %.3f+-%.3f ek %.3f+-%.3f'%tuple(x for i in range(3) for x in(B[:,i].mean(),B[:,i].std())))
