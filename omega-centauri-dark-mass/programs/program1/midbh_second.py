"""Program B, written from RULE.md, sharing no code with program A: unbinned likelihood, own potential solver (solve_ivp),
closed form for the lowered isothermal part, density from an energy integral, cluster/cusp/centre fitted as continuous numbers."""
import numpy as np, sys, time, os
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
from scipy.optimize import minimize
from scipy.special import erf
base=os.path.expanduser('WORK/'); GN=4.30091e-3; dist=5.43; pc=dist*1e3/206264.806; kv=4.74047*dist
# data, selection of Amendment 1
c=np.load(base+'data/core105.npz'); mu=np.hypot(c['pmra_corrected'],c['pmdec_corrected']); err=np.sqrt((c['pmra_corrected']*c['pmra_corrected_err'])**2+(c['pmdec_corrected']*c['pmdec_corrected_err'])**2)/mu
rad=np.sqrt(c['x']**2+c['y']**2); col=c['f625w']-c['f814w']; mag=c['f814w']; ref=(rad>30)&(rad<100)&(c['selection_hq_astrometry_and_membership']==1)
mid=np.arange(13.25,26,.5); loc=[];wid=[];use=[]
for t in mid:
    h=ref&(mag>=t-.25)&(mag<t+.25)
    if h.sum()>20: w=np.median(col[h]); loc.append(w); wid.append(1.48*np.median(np.abs(col[h]-w))); use.append(t)
incmd=np.abs(col-np.interp(mag,use,loc))<np.maximum(.08,4*np.interp(mag,use,wid))
sel=(err<.194)&(c['chi2x']<10)&(c['chi2y']<10)&(c['nused']>=20)&(c['baseline']>=20)&(c['nused']/np.maximum(c['nfound'],1)>=.85)&incmd&(rad<76)
sp=mu*kv; e1=np.sqrt((c['pmra_corrected_err']**2+c['pmdec_corrected_err']**2)/2)*kv
ring=sel&(rad>30); fast=np.sort(sp[ring&(sp>75)&(sp<300)]); rate=len(fast)/ring.sum()
hh=np.linspace(75,300,226); kd=np.array([np.exp(-(t-fast)**2/2/15**2).sum()+np.exp(-(t-(150-fast))**2/2/15**2).sum()+np.exp(-(t-(600-fast))**2/2/15**2).sum() for t in hh]); kd/=np.trapezoid(kd,hh); bgd=lambda v: rate*np.where(v<75,1/225.,np.interp(v,hh,kd)); qtot=rate*(1+75/225.)
I=np.where(sel&(rad<10)&(sp<300))[0]; X,Y,V,EE=c['x'][I],c['y'][I],sp[I],e1[I]
def kingpot(W0):
    dn=lambda w: np.exp(w)*erf(np.sqrt(w))-np.sqrt(4*w/np.pi)*(1+2*w/3) if w>0 else 0.
    s=solve_ivp(lambda x,y:[y[1],-9*dn(y[0])/dn(W0)-2*y[1]/x],[1e-4,60],[W0,0.],rtol=1e-8,atol=1e-10,dense_output=False,t_eval=np.geomspace(1e-4,60,1500),events=None); return s.t*4.1,W0-np.maximum(s.y[0],0)
KW=np.arange(4.75,8.3,.25); KP=[kingpot(w) for w in KW]; xr=np.geomspace(1e-3,60,900); KT=np.array([np.interp(xr,r,p) for r,p in KP])
u=np.linspace(np.arcsinh(1e-4/1e-3),np.arcsinh(40/1e-3),130); zz=1e-3*np.sinh(u); wz=1e-3*np.cosh(u)*(u[1]-u[0]); wz[0]*=.5; wz[-1]*=.5
gx,gw=np.polynomial.legendre.leggauss(64)
def lnlike(M,a,mx,vesc,W0,p,lnA,cx,cy,los=None):
    if not(57.9<=vesc<=70.1 and 4.95<=W0<=8.05 and -.51<=p<=.26 and abs(lnA)<=.70 and abs(cx)<=1.25 and abs(cy)<=1.25): return -1e9
    Et=vesc**2/2; s2=Et/W0; j=int(np.clip((W0-KW[0])/.25,0,len(KW)-2)); t=(W0-KW[j])/.25; pk=((1-t)*KT[j]+t*KT[j+1])*s2; A=np.exp(lnA); fc=1-np.exp(-W0); cut=np.exp(-W0)
    R=np.hypot(X-cx,Y-cy)*pc; r=np.hypot(R[:,None],zz[None,:]); phi=np.interp(r,xr,pk)-GN*M/np.hypot(r,a)-GN*mx*(1/np.hypot(r,1.85)-1/1.85)
    # tables in w (energy left after the seen motion): F(w)=int f dvz ; rho(phi)
    w=np.concatenate([-np.geomspace(1e-3,GN*M/max(a,1e-5)+5e3,220)[::-1],np.linspace(0,Et,160)]); vm=np.sqrt(2*(Et-w)); vb=np.sqrt(np.maximum(-2*w,0))
    up=np.sqrt(np.pi*s2/2)*np.exp(-np.maximum(w,-60*s2)/s2)*(erf(vm/np.sqrt(2*s2))-erf(vb/np.sqrt(2*s2)))-cut*(vm-vb)
    # for w<0 the first term is computed by quadrature to avoid overflow
    nq=vb[:,None]+(vm-vb)[:,None]*(gx+1)/2; q1=((np.exp(-(w[:,None]+nq**2/2)/s2)-cut)*gw/2).sum(1)*(vm-vb); up=np.where(w<0,q1,up)
    nb=vb[:,None]*(gx+1)/2; bd=(fc*A*(1+np.maximum(-(w[:,None]+nb**2/2),0)/s2)**p*gw/2).sum(1)*vb; F=2*(up+bd)
    nq2=(nq**2*(np.exp(-(w[:,None]+nq**2/2)/s2)-cut)*gw/2).sum(1)*(vm-vb); nb2=(nb**2*fc*A*(1+np.maximum(-(w[:,None]+nb**2/2),0)/s2)**p*gw/2).sum(1)*vb; rho=4*np.pi*(nq2+nb2)
    Sig=np.interp(phi,w,rho,right=0.)@wz
    k=np.array([-2.0202,-.9586,0,.9586,2.0202]); g=np.array([.0199532,.3936193,.9453087,.3936193,.0199532]); g=g/g.sum(); k=k*np.sqrt(2)
    # 2-D Gaussian error: nodes along the motion, small second-order term across it
    P=0.
    for kk,gg in zip(k,g): vt=np.maximum(V+kk*EE,.05); P=P+gg*2*np.pi*V*(np.interp(phi+(vt[:,None]**2+EE[:,None]**2)/2,w,F,right=0.)@wz)/Sig
    tot=np.log((1-qtot)*P+bgd(V)+1e-300).sum()-(cx*cx+cy*cy)/2
    if los is not None:
        for i,vz,ez in los:
            h=np.linspace(-3.5,3.5,29); gh=np.exp(-h*h/2); gh/=gh.sum(); En=phi[i][:,None]+V[i]**2/2+(vz+h*ez)**2/2
            fe=np.where(En<0,fc*A*(1+np.maximum(-En,0)/s2)**p,np.maximum(np.exp(-np.maximum(En,0)/s2)-cut,0)); num=wz@(fe@gh); den=wz@np.interp(phi[i]+V[i]**2/2,w,F,right=0.); tot+=np.log(.99*num/max(den,1e-300)+.01/400)
    return tot
def prof(M,a,mx,los=None,x0=(62.,6.,0.,0.,0.,.4),freeM=True):
    sc=np.array([3.,.6,.15,.4,.35,.35,.25]); f=lambda t:-lnlike(np.exp(t[6]) if freeM else M,a,mx,*t[:6],los=los); s0=np.r_[x0,np.log(max(M,1e-3))]
    if not freeM: s0,sc=s0[:6],sc[:6]
    b=None
    for rep in range(3):
        sim=np.vstack([s0]+[s0+np.eye(len(s0))[i]*sc[i]*(-1)**(rep+i) for i in range(len(s0))]); o=minimize(f,s0,method='Nelder-Mead',options=dict(initial_simplex=sim,maxfev=330,xatol=.01,fatol=.03)); s0=o.x
        if b is not None and b-o.fun<.1: b=min(b,o.fun); break
        b=o.fun
    return -b,o.x
if __name__=='__main__':
    t0=time.time(); print('stars',len(I),'fast share',rate,flush=True)
    if 'time' in sys.argv: t=time.time(); print('one call',lnlike(3e4,1e-4,0,62,6,0,0,0,.4)*0,'%.3f s'%(time.time()-t)); sys.exit()
    ids=c['ID'][I]; vs=232.99; w1,w2=1/2.7**2,1/6.76**2; mE=(28.9*w1+5.82*w2)/(w1+w2); sE=(w1+w2)**-.5*(28.9-5.82)/np.hypot(2.7,6.76)
    LOS=[(int(np.where(ids==i)[0][0]),a_,b_) for i,a_,b_ in ((532867,286.05-vs,35.3),(1422379,148.29-vs,8.15),(476492,190.53-vs,15.7),(476467,-.3,4.),(509644,mE,sE))]
    for tag,los in (('PM only',None),('PM+JWST',LOS)):
        res=[]
        for mx in (2.5e5,0.):
            L,x=prof(1e-3,1e-3,mx,los,freeM=False); res.append((mx,'none',L,x)); print(tag,'mx %.0e no dark body lnL %.2f'%(mx,L),np.round(x,2),'%.0f s'%(time.time()-t0),flush=True)
            for a in ((1e-4,.01,.02,.03,.045,.1,.2,.5) if mx>0 else (1e-4,.2,.5)):
                L,x=prof(3e4 if a<.05 else 4e4,a,mx,los); res.append((mx,a,L,x)); print(tag,'mx %.0e a %.4f lnL %.2f M %.3g'%(mx,a,L,np.exp(x[6])),np.round(x[:6],2),'%.0f s'%(time.time()-t0),flush=True)
        m=max(r[2] for r in res); print('RESULT',tag,'max %.2f'%m,'2dlnL:',[(r[0],r[1],round(2*(m-r[2]),1)) for r in res],flush=True)
    print('RESULT second done')
