# Second program: QUMOND test-particle simulation. Units GM=1, a0=1 (length r_M, velocity (GM a0)^1/4). External field along +z.
# Potential by Legendre expansion of the phantom source; orbits by logarithmic-Hamiltonian leapfrog; time-weighted samples.
import numpy as np,sys,time
from numpy.polynomial.legendre import leggauss,legval
ge=1.79
def nu(y): return 1/(-np.expm1(-np.sqrt(np.maximum(y,1e-12))))
lo,hi=0.5,3.
for _ in range(80):
    m=(lo+hi)/2
    if m*nu(m)<ge: lo=m
    else: hi=m
ye=(lo+hi)/2;nue=nu(ye)
L=9;NR=900;lr=np.linspace(np.log(1e-3),np.log(3e3),NR);r=np.exp(lr);dl=lr[1]-lr[0]
mu,wt=leggauss(64);st=np.sqrt(1-mu**2)
P=np.array([legval(mu,np.eye(L)[l]) for l in range(L)]);dP=np.array([legval(mu,np.polynomial.legendre.legder(np.eye(L)[l])) if l else 0*mu for l in range(L)])
def potential(on=True):
    gr=-1/r[:,None]**2+ye*mu;gt=-ye*st+0*r[:,None];n=nu(np.hypot(gr,gt))
    Pr=(n-1)*gr-(nue-1)*ye*mu;Pt=(n-1)*gt+(nue-1)*ye*st
    l=np.arange(L);p=np.einsum('rm,lm,m->lr',Pr,P,wt)*(2*l+1)[:,None]/2
    q=np.zeros_like(p);dth=-st*dP
    for k in range(1,L): q[k]=np.einsum('rm,m,m->r',Pt,dth[k],wt)*(2*k+1)/(2*k*(k+1))
    D=np.gradient(r**2*p,lr,axis=1)/r**3-(l*(l+1))[:,None]*q/r
    F=np.zeros((L,NR))
    for k in range(L):
        a=D[k]*r**(k+3);b=D[k]*r**(2-k)
        A=np.concatenate([[0],np.cumsum((a[1:]+a[:-1])/2*dl)]);B=np.concatenate([[0],np.cumsum((b[1:]+b[:-1])/2*dl)]);B=B[-1]-B
        # analytic outer tail for l=0,2 (D ~ r^-3 times const) beyond the grid is negligible for k>=1; k=0 constant is irrelevant
        F[k]=(A*r**(-k-1.)+B*r**k)/(2*k+1)
    F[0]-=F[0][-1]
    return F if on else 0*F
class Pot:
    def __init__(s,on=True):
        s.F=potential(on);s.on=on
    def lin(s,rr):
        t=(np.log(rr)-lr[0])/dl;i=np.clip(t.astype(int),0,NR-2);w=np.clip(t-i,0,1);return s.F[:,i]*(1-w)+s.F[:,i+1]*w,(s.F[:,i+1]-s.F[:,i])/dl/rr
    def both(s,X):
        rr=np.sqrt((X**2).sum(0));c=X[2]/rr
        if not s.on: return -1/rr,-X/rr**3
        f,df=s.lin(rr);Pl=[np.ones_like(c),c];dPl=[0*c,1+0*c]
        for k in range(2,L): Pl.append(((2*k-1)*c*Pl[-1]-(k-1)*Pl[-2])/k);dPl.append(dPl[-2]+(2*k-1)*Pl[k-1])
        Pl=np.array(Pl);dPl=np.array(dPl);phi=(f*Pl).sum(0)-1/rr
        dr=(df*Pl).sum(0)+1/rr**2;dc=(f*dPl).sum(0)
        a=-dr*X/rr;zh=np.zeros_like(X);zh[2]=1;a-=dc*(zh-c*X/rr)/rr
        return phi,a
def rnd(rng,n): v=rng.normal(size=(3,n));return v/np.sqrt((v**2).sum(0))
def kepler(rng,n,alpha,la0=np.log(.15),la1=np.log(60),slope=-.6):
    q=rng.random(n);a=(np.exp(slope*la0)+q*(np.exp(slope*la1)-np.exp(slope*la0)))**(1/slope)   # dN/dln a ~ a^slope
    e=np.minimum(rng.random(n)**(1/(alpha+1)),.998);Mn=rng.random(n)*2*np.pi;E=Mn+e*np.sin(Mn)
    for _ in range(60): E-=(E-e*np.sin(E)-Mn)/(1-e*np.cos(E))*.9
    u=rnd(rng,n);w=rnd(rng,n);w-=(w*u).sum(0)*u;w/=np.sqrt((w**2).sum(0))
    X=a*((np.cos(E)-e)*u+np.sqrt(1-e*e)*np.sin(E)*w);V=a**-.5/(1-e*np.cos(E))*(-np.sin(E)*u+np.sqrt(1-e*e)*np.cos(E)*w)
    return X,V,a
def evolve(pot,X,V,a,norb=250,nstep=60,keep=24,rng=None):
    # h set so that nstep steps ~ one orbit; phi0 offset makes U=-phi+const positive (l=0 constant chosen 0 at infinity)
    phi,_=pot.both(X);B=-(.5*(V**2).sum(0)+phi)
    bad=B<=1e-3;h=2*np.pi/nstep*np.sqrt(np.maximum(1/(2*np.maximum(B,1e-3)),1e-9))**1*1.0  # ds with t'=1/(T+B)~r: period=2pi a^1.5, <1/r>=1/a -> S=2pi sqrt(a)
    out=[];N=norb*nstep;marks=set((N*(.4+.6*(np.arange(keep)+rng.random(keep))/keep)).astype(int))
    X=X.copy();V=V.copy()
    for i in range(N):
        g=h/(.5*(V**2).sum(0)+B);X+=.5*g*V
        phi,A=pot.both(X);V+=h/(-phi)*A
        g=h/(.5*(V**2).sum(0)+B);X+=.5*g*V
        if i in marks: out.append((X.copy(),V.copy(),np.where(bad,0,g)))
    return out
def fE(pot,rng,n,p=2.1):
    # fully mixed population f(E)~|E|^p : density ~ |Phi|^(p+1.5), isotropic velocities
    m=n*6;R=np.exp(rng.uniform(np.log(.05),np.log(120),m));d=rnd(rng,m);X=d*R;phi,_=pot.both(X);W=(-phi)**(p+1.5)*R**3;W/=W.max()
    k=rng.random(m)<W*1.0;k=rng.choice(m,n,p=W/W.sum());X=X[:,k];phi=phi[k]
    q=rng.beta(1.5,p+1,n);V=rnd(rng,n)*np.sqrt(2*q*-phi);return X,V
def project(rng,X,V,W,nlos=4):
    res=[]
    for _ in range(nlos):
        k=rnd(rng,X.shape[1]);xs=X-(X*k).sum(0)*k;vs=V-(V*k).sum(0)*k
        s=np.sqrt((xs**2).sum(0));v=np.sqrt((vs**2).sum(0));z=np.zeros_like(X);z[2]=1;g=z-k*k[2]
        sb2=(g**2).sum(0);T=(xs[2]/s)**2-.5*sb2           # (z.s)^2 - sb2/2  = sb2 cos2phi/2 ; z sky-projection dot s = xs_z/s
        Tv=(vs[2]/v)**2-.5*sb2;c2p=2*((xs*vs).sum(0)/s/v)**2-1
        res.append(np.array([s,v*np.sqrt(s),T,2*Tv,c2p,sb2,W]))   # 2Tv = sb2 cos2chi
    return np.concatenate(res,1)
if __name__=='__main__':
    mode,seed,n=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]);UL=mode[0]=='U';mode=mode[UL:];wa=None;rng=np.random.default_rng(seed)
    pot=Pot(mode[0]!='n');t0=time.time()
    if mode=='pot':
        for rr in (.3,.7,1.,2.3,8.,30.,300.):
            X=np.array([[0,0],[0,rr],[rr,0.]]);p,a=pot.both(X);X2=np.array([[0.],[0],[-rr]]);p2,a2=pot.both(X2);print(rr,'boost along(+,-)',np.round([-a[2,0]*rr**2,a2[2,0]*rr**2],4),'across',np.round(-a[1,1]*rr**2,4),'phi*r along/across',np.round(-p*rr,4))
        print('ye',ye,'nue',nue,'far zone expected along',nue,'phi across/along',1+ye*(nu(ye*1.0001)-nue)/(nue*ye*1e-4)/2);sys.exit()
    if mode[1:]=='mix': X,V=fE(pot,rng,n*20);S=project(rng,X,V,np.ones(X.shape[1]))
    else:
        al={'th':1.,'su':1.5,'xx':2.2}[mode[1:3]];cut=mode[3:]=='14';X,V,a=kepler(rng,n,al,la1=np.log(14 if cut else 60),slope=1e-9 if UL else -.6);wa=a**-.6 if UL else np.ones(n)   # U: uniform in ln a with weights, more orbits at large u
        if mode[0]=='b':          # speed raised at birth by the local radial boost, so that orbit shapes and pointing stay as in Newton
            A=pot.both(X)[1];V*=np.sqrt(np.maximum(-(A*X).sum(0)*np.sqrt((X**2).sum(0)),.5))
        if mode[0]=='s': V*=1.12          # born with speeds scaled up to the MOND binding (virialised birth)
        ev=evolve(pot,X,V,a,norb=int(sys.argv[4]),rng=rng);mw=np.maximum(np.mean([q[2] for q in ev],0),1e-12)   # every orbit gets the same total time weight
        S=np.concatenate([project(rng,x,v,w/mw*wa,2) for x,v,w in ev],1)
    np.save(f'./sim_{"U"*UL}{mode}_{seed}.npy',S.astype('f4'));print('RESULT',mode,seed,S.shape,round(time.time()-t0,1))
