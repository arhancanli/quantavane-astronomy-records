"""Own program for the raw DR4 positions of the false companions. Nothing imported from the first program.
Derivation. Barycentric vector of the star: r(t) = r0 [ u + (mu t) + rho t u ], mu perpendicular to u, rho = v_r/r0 (1/yr). Seen direction, tangent plane at u:
  xi(t) = mu t / (1 + rho t),  parallax(t) = plx / (1 + rho t).
To second order xi = mu t - rho mu t^2: an acceleration -2 rho mu. Gaia adds rho_used mu t^2 to undo it; if v_used is wrong a false acceleration 2 (rho_used - rho_true) mu stays.
Data model per CCD: w = (a + xi_ra) sin psi + (d + xi_dec) cos psi + plx(t) f + companion(t). Robust: Student-like weights (iterated), errors scaled per star; the companion is the PUBLISHED solution or an orbit fitted anew."""
import numpy as np,csv,sys,json
from scipy.optimize import least_squares
B='../'; AU=1.495978707e8; YR=365.25*86400; M=np.pi/648e6
RHO=lambda v,plx: v*plx*M/AU*YR
def load(s,sub='ea',mean=False):
    z=np.load(B+'data/%s/%s.npz'%(sub,s),allow_pickle=True); o=[]
    for i,t in enumerate(z['transit_id'].astype(np.int64)):
        b=float(z['obs_time_bary_corr'][i]); a=[np.array([np.nan if q is None else float(q) for q in z[c][i]]) for c in('centroid_pos_al','centroid_pos_error_al','scan_pos_angle','used_by_agis_al')]; ok=np.isfinite(a[0]+a[1]+a[2])&(a[3]>0)
        T=((int(t)>>17)*204800*1.00000001+1.206873e17+b)/1e9/YR-(2457936.0-2455197.5)/365.25; f=float(z['parallax_factor_al'][i])
        if ok.any() and np.isfinite(T): o+=[(T,np.radians(p),f,w,e,i) for w,e,p in zip(a[0][ok],a[1][ok],a[2][ok])]
    return np.array(sorted(o)).T
def kep(t,P,e,tp,om,Om,i,a0):
    """P, tp in years; angles in radians; returns (ra*, dec) path"""
    m=2*np.pi*(t-tp)/P; E=m+e*np.sin(m)
    for _ in range(40): E=E-(E-e*np.sin(E)-m)/(1-e*np.cos(E))
    X,Y=np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E); co,so,cO,sO,ci=np.cos(om),np.sin(om),np.cos(Om),np.sin(Om),np.cos(i)
    A,B_,F,G=co*cO-so*sO*ci,co*sO+so*cO*ci,-so*cO-co*sO*ci,-so*sO+co*cO*ci; return a0*(B_*X+G*Y),a0*(A*X+F*Y)
def fitlin(d,v,c=None,quad=False,free=False,it=30):
    """robust straight-line fit at velocity v; c = companion displacement along scan; quad: two accelerations free; free: velocity free. returns params, cov, robust chi2, scale"""
    t,p,f,w,e,_=d; s,k=np.sin(p),np.cos(p); y=w-(0 if c is None else c); x=fitlin(d,v,c,quad)[0][:5] if free else np.array([0,0,1.,0,0]); wt=np.ones(len(t)); out=None; vv=v
    for n in range(it):
        r=RHO(vv,x[2]); q=1/(1+r*t); C=[s,k,f*q,t*q*s,t*q*k]
        if quad: C+=[t*t/2*s,t*t/2*k]
        if free: g=-(x[3]*s+x[4]*k)*t*t*q*q*RHO(1.,x[2])-f*x[2]*t*q*q*RHO(1.,x[2]); C+=[g]
        Am=np.array(C).T; yy=y+(g*vv if free else 0); W=np.sqrt(wt)/e; N=(Am*W[:,None]); X=np.linalg.lstsq(N,yy*W,rcond=None)[0]; rr=(yy-Am@X)/e; sc=1.4826*np.median(abs(rr)); wt=1/(1+(rr/(3*max(sc,.5)))**2)**1
        x=X[:5]
        if free: vv=X[-1]
        out=X
    S=max(1.,sc); chi=float((9*S*S*np.log1p((rr/(3*S))**2)).sum()); cov=np.linalg.inv(N.T@N)*S*S*1.15; return out,cov,chi,S
def tr(d):
    """number of transits"""
    return len(set(d[5]))
def orbfit(d,v,starts,S):
    """orbit fitted anew on positions corrected with velocity v; same loss as fitlin (fixed scale S). returns best params and loss"""
    t,p,f,w,e,_=d; s,k=np.sin(p),np.cos(p)
    def design(q):
        P,ec,tp=np.exp(q[0]),.98/(1+np.exp(-q[1])),q[2]; m=2*np.pi*(t-tp)/P; E=m+ec*np.sin(m)
        for _ in range(25): E=E-(E-ec*np.sin(E)-m)/(1-ec*np.cos(E))
        X,Y=np.cos(E)-ec,np.sqrt(1-ec*ec)*np.sin(E); r=RHO(v,pl[0]); u=1/(1+r*t); return np.array([s,k,f*u,t*u*s,t*u*k,X*s,Y*s,X*k,Y*k]).T
    pl=[fitlin(d,v)[0][2]]
    def sol(q):
        A=design(q); wt=np.ones(len(t))
        for _ in range(6):
            W=np.sqrt(wt)/e; x=np.linalg.lstsq(np.vstack([A*W[:,None],1e-6*np.eye(9)]),np.r_[w*W,np.zeros(9)],rcond=None)[0]; r=(w-A@x)/e; wt=1/(1+(r/(3*S))**2)
        return x,float((9*S*S*np.log1p((r/(3*S))**2)).sum())
    from scipy.optimize import minimize
    best=None
    for q0 in starts:
        m=minimize(lambda q:sol(q)[1]+1e3*max(0,q[0]-np.log(11))**2+1e3*max(0,np.log(.05)-q[0])**2,q0,method='Nelder-Mead',options=dict(maxiter=400,xatol=1e-4,fatol=.01,initial_simplex=[q0,q0+np.array([.08,0,0]),q0+np.array([0,.6,0]),q0+np.array([0,0,.15])]))
        if best is None or m.fun<best[1]: best=(m.x,m.fun)
    q=best[0]; x,l=sol(q); Bt,Gt,At,Ft=x[5:9]; u=(At**2+Bt**2+Ft**2+Gt**2)/2; vv=At*Gt-Bt*Ft; a0=np.sqrt(u+np.sqrt(max(u*u-vv*vv,0))); inc=np.degrees(np.arccos(np.clip(vv/a0**2,-1,1))); wp=np.arctan2(Bt-Ft,At+Gt); wm=np.arctan2(-Bt-Ft,At-Gt); Om=np.degrees((wp-wm)/2)%180; tp=q[2]; P=np.exp(q[0]); tp=tp-P*np.round(tp/P); return dict(P=P*365.25,e=.98/(1+np.exp(-q[1])),a0=float(a0),i=float(inc),Om=float(Om),tp=float(tp*365.25),loss=l)
