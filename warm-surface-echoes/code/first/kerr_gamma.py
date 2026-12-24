# Exact reflection of the Kerr barrier (s=-2, l=m=2) from our own Teukolsky integration. Output: R2(a,w)=|R_BH|^2 on a grid, M=1.
import numpy as np,sys
from scipy.integrate import solve_ivp
def angE(aw,m=2,s=-2,l=2,n=12): # spin-weighted spheroidal eigenvalue E (Press-Teukolsky), spectral method
    L=np.arange(max(abs(m),abs(s)),max(abs(m),abs(s))+n)
    def CG(l1,l2,k): # <l1| x^k |l2>
        def c1(l): return -m*s/(l*(l+1.)) if l>0 else 0.
        def up(l): return np.sqrt(((l+1)**2-m*m)*((l+1)**2-s*s)/((2*l+1.)*(2*l+3)))/(l+1)
        X=np.diag([c1(x) for x in L]).astype(float)
        for i in range(n-1): X[i,i+1]=X[i+1,i]=up(L[i])
        return X if k==1 else X@X
    X=CG(0,0,1); X2=X@X; H=-np.diag(L*(L+1.))+aw*aw*X2-2*aw*s*X
    return np.sort(-np.linalg.eigvalsh(H))[l-L[0]]    # E -> l(l+1)
def refl(a,w,m=2,s=-2,rout=None):
    E=angE(a*w); lam=E-s*(s+1)+a*a*w*w-2*a*m*w; rp=1+np.sqrt(1-a*a); rm=2-rp
    K=lambda r:(r*r+a*a)*w-a*m
    D=lambda r:(r-rp)*(r-rm)
    # D^{-s} d/dr(D^{s+1} R') + ((K^2-2is(r-1)K)/D+4iswr-lam)R=0  ->  R''=-(s+1)(2r-2)/D R' - V/D R
    def rhs(r,y): d=D(r); k=K(r); V=(k*k-2j*s*(r-1)*k)/d+4j*s*w*r-lam; return [y[1],-(s+1)*(2*r-2)/d*y[1]-V/d*y[0]]
    # Frobenius start at r+: R=(r-rp)^al * sum c_n x^n, ingoing: al=-s-i K(rp)/(rp-rm)
    kp=K(rp); dr=rp-rm; al=-s-1j*kp/dr; N=14; x0=.02*dr
    # polynomial form: x^2(x+dr)^2 R''+(s+1)(2x+dr) x(x+dr) R' + (K^2-2is(x+rp-1)K+(4isw(x+rp)-lam)x(x+dr))R=0
    P=np.polynomial.polynomial; Kx=np.array([kp,2*rp*w,w],complex); xd=np.array([0,dr,1.],complex); q=P.polyadd(P.polymul(Kx,Kx),P.polymul(-2j*s*np.array([rp-1,1.]),Kx)); q=P.polyadd(q,P.polymul(np.array([4j*s*w*rp-lam,4j*s*w]),xd))
    p2=np.array([dr*dr,2*dr,1.]); p1=(s+1)*P.polymul(np.array([dr,2.]),np.array([dr,1.])); c=[1+0j]
    for k in range(1,N):
        S=0
        for j in range(1,min(k,6)+1):
            b=al+k-j; t=(p2[j] if j<3 else 0)*b*(b-1)+(p1[j] if j<3 else 0)*b+(q[j] if j<len(q) else 0); S+=t*c[k-j]
        b=al+k; c.append(-S/(p2[0]*b*(b-1)+p1[0]*b+q[0]))
    c=np.array(c); n=np.arange(N); y0=np.exp(al*np.log(x0))*np.sum(c*x0**n); y1=np.exp(al*np.log(x0))*np.sum(c*(al+n)*x0**(n-1.))
    ro=rout or max(40.,12/w); s_=solve_ivp(rhs,(rp+x0,ro),[y0,y1],method='DOP853',rtol=1e-12,atol=1e-30); R,Rp=s_.y[:,-1]
    # asymptotic series R ~ e^{+-i w r*} r^p sum d_n r^-n, by recurrence from the same equation, matched at ro
    def asy(sg):
        # write R=e^{sg i w r} r^{b} sum d_n r^{-n}; b: outgoing (sg=+) 2iw-2s-1; ingoing -2iw-1
        b=sg*2j*w-(2*s+1 if sg>0 else 1); g=sg*1j*w; NN=26
        D2=np.array([1,-4,4+2*a*a,-4*a*a,a**4],complex) # D^2 in powers r^4..r^0
        p=(s+1)*np.polymul([2,-2],[1,-2,a*a]); Kp=np.array([w,0,a*a*w-a*m],complex); Q=np.polyadd(np.polymul(Kp,Kp),np.polymul(-2j*s*np.array([1,-1]),Kp)); Q=np.polyadd(Q,np.polymul([4j*s*w,-lam],[1,-2,a*a]))
        d=[1+0j]
        def co(e,j): # coefficient of r^{4+e-j} e^{gr} when acting on r^e e^{gr}: R''->g^2+2ge/r+e(e-1)/r^2, R'->g+e/r
            v=0
            if j<=4: v+=D2[j]*g*g
            if 0<=j-1<=4: v+=D2[j-1]*2*g*e
            if 0<=j-2<=4: v+=D2[j-2]*e*(e-1)
            if 0<=j-1<=3: v+=p[j-1]*g
            if 0<=j-2<=3: v+=p[j-2]*e
            if j<=4: v+=Q[j]
            return v
        for k in range(1,NN): d.append(-sum(co(b-k+j,j+1)*d[k-j] for j in range(1,min(k,5)+1))/co(b-k,1))
        t=np.array([d[i]*ro**(-i) for i in range(NN)]); i_=np.argmin(abs(t[1:]))+1; t=t[:i_+1]; n=np.arange(len(t)); f=np.sum(t); fp=np.sum(t*(g+(b-n)/ro)); e=np.exp(g*ro+b*np.log(ro)); return f*e,fp*e
    u,up=asy(1); v,vp=asy(-1); W=u*vp-up*v; Bref=(R*vp-Rp*v)/W; Binc=(u*Rp-up*R)/W
    Q=E+a*a*w*w-2*a*w*m; C2=(Q*Q+4*a*w*m-4*a*a*w*w)*((Q-2)**2+36*a*w*m-36*a*a*w*w)+(2*Q-1)*(96*a*a*w*w-48*a*w*m)+144*w*w*(1-a*a)
    return abs(Bref)**2*C2/(256*w**8*abs(Binc)**2)
if __name__=='__main__':
    for a in (0.,.3,.67,.8):
        rp=1+np.sqrt(1-a*a); OH=a/2/rp; print('a',a,'E(aw=.3)',round(angE(.3*a),6),' R2 at w=2OH (must be 1):',[round(refl(a,2*OH),8)] if a else '-', [ (w,round(refl(a,w),6)) for w in (.2,.3,.37,.45,.5,.55,.65)], 'rout x1.5:',round(refl(a,.45,rout=60.),6))
    A=np.linspace(.40,.92,27); W=np.linspace(.06,1.1,105); T=np.array([[refl(a,w) for w in W] for a in A]); np.savez(sys.argv[1],A=A,W=W,R2=T); print('RESULT table',T.shape,'finite',np.isfinite(T).all(),'min %.3g max %.4f'%(T.min(),T.max()))
