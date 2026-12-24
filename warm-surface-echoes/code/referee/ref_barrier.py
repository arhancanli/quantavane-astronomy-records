# Referee's own Kerr barrier (s=-2,l=m=2), written from scratch: Sasaki-Nakamura equation, angular eigenvalue by collocation in x.
# "in" solution -> modulus of the reflection; "up" solution (wave sent from the horizon side) -> phase of the reflection seen from inside.
import numpy as np,sys,os
from scipy.integrate import solve_ivp,quad
E=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'
def lamb(a,w,m=2,s=-2,n=26):
    c=a*w; x,_=np.polynomial.legendre.leggauss(n); X=x[:,None]-x[None]; np.fill_diagonal(X,1); p=X.prod(1); D=p[:,None]/p[None]/X; np.fill_diagonal(D,0); np.fill_diagonal(D,-D.sum(1)); D2=D@D
    q=1+x; I=np.eye(n); S0=np.diag(q**2); S1=np.diag(q**2)@D+np.diag(2*q); S2=np.diag(q**2)@D2+np.diag(4*q)@D+2*I
    L=np.diag(1-x*x)@S2-np.diag(2*x)@S1+np.diag(c*c*x*x-2*c*s*x-(m+s*x)**2/(1-x*x)+s)@S0; ev=np.linalg.eigvals(np.diag(q**-2.)@L); ev=np.sort((-ev[abs(ev.imag)<1e-6]).real); A=ev[0]
    return A+c*c-2*m*c
class SN:
    def __init__(s,a,w,m=2):
        s.a,s.w,s.m=a,w,m; s.lam=l=lamb(a,w,m); s.rp=1+np.sqrt(1-a*a); s.rm=2-s.rp; s.k=w-m*a/(2*s.rp); g=a*w-m
        s.c=np.array([-12j*w+l*(l+2)-12*a*w*g,8j*a*(3*a*w-l*g),-24j*a*g+12*a*a*(1-2*g*g),24j*a**3*g-24*a*a,12*a**4])
    def rs(s,r): return r+2/(s.rp-s.rm)*(s.rp*np.log((r-s.rp)/2)-s.rm*np.log((r-s.rm)/2))
    def FU(s,r):
        a,w,m,l=s.a,s.w,s.m,s.lam; D=(r-s.rp)*(r-s.rm); D1=2*(r-1); K=(r*r+a*a)*w-m*a; K1=2*r*w; h=r*r+a*a
        # beta=2 Delta(-iK+r-1-2Delta/r)
        q=-1j*K+r-1-2*D/r; q1=-1j*K1+1-2*D1/r+2*D/r**2; q2=-2j*w-4/r+4*D1/r**2-4*D/r**3; b=2*D*q; b1=2*(D1*q+D*q1); b2=2*(2*q+2*D1*q1+D*q2)
        # alpha=-iK beta/D^2+3iK'+lam+6D/r^2 = -2iKq/D+...
        al=-2j*K*q/D+3j*K1+l+6*D/r**2; al1=-2j*(K1*q/D+K*q1/D-K*q*D1/D**2)+6j*w+6*D1/r**2-12*D/r**3
        V=-(K*K+4j*(r-1)*K)/D+8j*w*r+l
        e=sum(s.c[i]*r**-i for i in range(5)); e1=sum(-i*s.c[i]*r**(-i-1) for i in range(5))
        # (2alpha+beta'/D)' ; beta'/D=2(D1 q/D+q1)
        bD=b1/D; bD1=b2/D-b1*D1/D**2; U1=V+D*D/b*((2*al1+bD1)-e1/e*(al+bD))
        G=-2*(r-1)/h+r*D/h**2; G1=-2/h+4*r*(r-1)/h**2+(D+r*D1)/h**2-4*r*r*D/h**3; F=e1/e*D/h; U=D*U1/h**2+G*G+D*G1/h-F*G
        return F,U
    def rhs(s,x,y): 
        r=y[2].real; F,U=s.FU(r); D=(r-s.rp)*(r-s.rm); return [y[1],F*y[1]+U*y[0],D/(r*r+s.a**2)+0j]
    def Q(s,r): # after X=sqrt(eta)Y: Y''=-Q Y
        F,U=s.FU(r); d=1e-3*r; f=lambda r_: s.FU(r_)[0]; F1=(f(r+d)-f(r-d))/(2*d)*(r-s.rp)*(r-s.rm)/(r*r+s.a**2); return -(U+F*F/4-F1/2),F
    def wkb(s,r): # log-derivative factors of X_+- at r and amplitudes: X=sqrt(eta/c0) Q^-1/4 exp(+-i int sqrt Q)
        Q,F=s.Q(r); d=1e-3*r; Q1=(s.Q(r+d)[0]-s.Q(r-d)[0])/(2*d)*(r-s.rp)*(r-s.rm)/(r*r+s.a**2); sq=np.sqrt(Q); e=sum(s.c[i]*r**-i for i in range(5)); g=np.sqrt(e/s.c[0])*(s.w**2/Q)**.25; return g,F/2-Q1/Q/4,sq
def run(a,w,ro=400.,eps=1e-6):
    s=SN(a,w); r0=s.rp+eps; x0=s.rs(r0); x1=s.rs(ro); kw=dict(method='DOP853',rtol=1e-10,atol=1e-13)
    y=solve_ivp(s.rhs,(x0,x1),[1+0j,-1j*s.k,r0+0j],**kw).y[:,-1]; r=y[2].real; g,c,sq=s.wkb(r); u=(y[1]/y[0]-c)/(1j*sq); refl=abs((1+u)/(1-u)); phi=0. # |X_ref/X_inc| (WKB factor equal for both up to the small imaginary part of int sqrt Q)
    f=lambda v: (np.sqrt(s.Q(1/v)[0])-w).imag*((1/v**2+a*a)/((1/v-s.rp)*(1/v-s.rm)))/v**2; im=quad(f,1e-5,1/ro,limit=60)[0]  # Im int sqrt Q dr* from ro to infinity
    refl*=np.exp(-2*im)
    l=s.lam; g_=a*w-2; C2=((l+2)**2+4*a*w*2-4*a*a*w*w)*(l*l+36*a*w*2-36*a*a*w*w)+(2*l+3)*(96*a*a*w*w-48*a*w*2)+144*w*w*(1-a*a); R2=C2/abs(s.c[0])**2*refl**2
    # up
    Y=[g,g*(c+1j*sq),ro+0j]; y=solve_ivp(s.rhs,(x1,x0),Y,**kw).y[:,-1]; k=s.k
    if abs(k)<1e-6: return R2,np.nan
    x_=x0; Ci=(y[0]+y[1]/(1j*k))/2*np.exp(-1j*k*x_); Cr=(y[0]-y[1]/(1j*k))/2*np.exp(1j*k*x_); return R2,Cr/Ci
if __name__=='__main__':
    z=np.load(E+'data/kerr_R2.npz'); from scipy.interpolate import RegularGridInterpolator as RG; T=RG((z['A'],z['W']),z['R2'],method='cubic')
    print('lambda(a=0,w=.3) %.6f (4)  lambda(.68,.4) %.6f'%(lamb(0,.3),lamb(.68,.4)))
    d=0
    for a in (.46,.565,.68,.84):
        o=[]
        for w in (.2,.3,.4,.5,.6):
            R2,ph=run(a,w); t=float(T((a,w))); d=max(d,abs(R2-t)); o.append('%.2f: %.5f/%.5f %+.2f'%(w,R2,t,np.angle(ph)))
        print('a',a,'2OmH %.4f'%(a/(1+np.sqrt(1-a*a))),' R2 mine/theirs, phase |',' | '.join(o),flush=True)
    print('RESULT barrier check, largest difference in R2 %.1e'%d)
    A=np.arange(.42,.905,.04); W=np.arange(.10,.96,.02)+.0007; P=np.array([[run(a,w) for w in W] for a in A]); np.savez(E+'check2/barrier.npz',A=A,W=W,R2=P[...,0].real,ph=np.unwrap(np.angle(P[...,1]),axis=1)); print('RESULT table',P.shape,'finite',np.isfinite(P).all(),'R2 min %.2g max %.4f; largest difference to theirs %.1e'%(P[...,0].real.min(),P[...,0].real.max(),max(abs(P[i,j,0].real-float(T((A[i],W[j])))) for i in range(len(A)) for j in range(len(W)))))
