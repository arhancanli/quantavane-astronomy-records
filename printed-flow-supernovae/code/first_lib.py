"""First program: cosmology, linear velocity covariance, samples, estimators."""
import os,numpy as np,pandas as pd
from scipy.special import spherical_jn
from scipy.interpolate import interp1d
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); D=os.path.join(HERE,'sources')
CL=299792.458; OM=0.3111; OB=0.0490; H=0.6766; NS=0.9665; S8=0.8102; K5=5/np.log(10)
# printed values, Watkins et al. 2023, Table 1 (km/s, galactic l and b in degrees)
W200=(419.,298.,-8.,36.); W150=(387.,297.,-6.,28.)
def unit(l,b): l,b=np.radians(l),np.radians(b); return np.stack([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)],-1)
R_GAL=np.array([[-0.0548755604162154,-0.8734370902348850,-0.4838350155487132],[0.4941094278755837,-0.4448296299600112,0.7469822444972189],[-0.8676661490190047,-0.1980763734312015,0.4559837761750669]])
def eq2gal(ra,dec): v=unit(ra,dec)@R_GAL.T; return np.degrees(np.arctan2(v[...,1],v[...,0]))%360,np.degrees(np.arcsin(np.clip(v[...,2],-1,1)))
CMB=369.82*unit(264.021,48.253)
def zcmb(zh,n): b=n@CMB/CL; g=1/np.sqrt(1-(369.82/CL)**2); return (1+np.asarray(zh))*g*(1+b)-1
_z=np.linspace(0,0.3,6001); _e=1/np.sqrt(OM*(1+_z)**3+1-OM); _dc=np.concatenate([[0],np.cumsum((_e[1:]+_e[:-1])/2*np.diff(_z))])*CL/100
def Dc(z): return np.interp(z,_z,_dc)                      # comoving distance, Mpc/h
def E(z): return np.sqrt(OM*(1+z)**3+1-OM)
def mu(zc,zh): return 5*np.log10((1+zh)*Dc(zc))+25         # h=1
def slope(zc): return K5*CL/(100*E(zc))/Dc(zc)*(1+zc)/CL   # -d mu / d v at fixed observed redshift (mag per km/s)
# --- linear power, Eisenstein and Hu 1998 with wiggles
def _eh(k):
    om=OM*H*H; ob=OB*H*H; fb=OB/OM; fc=1-fb; T=2.7255/2.7; k=k*H
    zeq=2.5e4*om*T**-4; keq=7.46e-2*om*T**-2
    b1=0.313*om**-0.419*(1+0.607*om**0.674); b2=0.238*om**0.223; zd=1291*om**0.251/(1+0.659*om**0.828)*(1+b1*ob**b2)
    R=lambda z:31.5*ob*T**-4*(1e3/z); Rd,Req=R(zd),R(zeq)
    s=2/(3*keq)*np.sqrt(6/Req)*np.log((np.sqrt(1+Rd)+np.sqrt(Rd+Req))/(1+np.sqrt(Req)))
    ks=1.6*ob**0.52*om**0.73*(1+(10.4*om)**-0.95); q=k/(13.41*keq)
    a1=(46.9*om)**0.670*(1+(32.1*om)**-0.532); a2=(12*om)**0.424*(1+(45*om)**-0.582); ac=a1**-fb*a2**(-fb**3)
    bb1=0.944/(1+(458*om)**-0.708); bb2=(0.395*om)**-0.0266; bc=1/(1+bb1*(fc**bb2-1))
    def T0(a,b): C=14.2/a+386/(1+69.9*q**1.08); L=np.log(np.e+1.8*b*q); return L/(L+C*q*q)
    f=1/(1+(k*s/5.4)**4); Tc=f*T0(1,bc)+(1-f)*T0(ac,bc)
    y=(1+zeq)/(1+zd); G=y*(-6*np.sqrt(1+y)+(2+3*y)*np.log((np.sqrt(1+y)+1)/(np.sqrt(1+y)-1)))
    ab=2.07*keq*s*(1+Rd)**-0.75*G; bn=8.41*om**0.435; bbn=0.5+fb+(3-2*fb)*np.sqrt((17.2*om)**2+1)
    st=s/(1+(bn/(k*s))**3)**(1/3); x=k*st; Tb=(T0(1,1)/(1+(k*s/5.2)**2)+ab/(1+(bbn/(k*s))**3)*np.exp(-(k/ks)**1.4))*np.sinc(x/np.pi)
    return fb*Tb+fc*Tc
_k=np.geomspace(1e-5,10,6000); _w=np.gradient(np.log(_k))*_k
_th=lambda x: 3*(np.sin(x)-x*np.cos(x))/x**3
_P=_k**NS*_eh(_k)**2; _P*=S8**2/np.sum(_w*_k**2*_P*_th(_k*8)**2/(2*np.pi**2))
FG=OM**0.55; _amp=(100*FG)**2/(2*np.pi**2)
def tables(W=None,rmax=1200.):
    """K0,K2 so that <v_i(0) v_j(A)> = d_ij K0(A) + Ahat_i Ahat_j K2(A)"""
    r=np.concatenate([np.linspace(0,200,401),np.linspace(202,rmax,500)]); g=_amp*_P*_w*(1 if W is None else W)
    x=np.outer(r,_k); j0=spherical_jn(0,x); j2=spherical_jn(2,x); a=(j0+j2)@g/3; b=-(j2@g)
    return interp1d(r,a,'cubic'),interp1d(r,b,'cubic')
def wth(R): return _th(_k*R)
_T=None
def Cvv(n,r,m=None,s=None):
    global _T
    if _T is None: _T=tables()
    m=n if m is None else m; s=r if s is None else s
    x=n*r[:,None]; y=m*s[:,None]; A=x[:,None,:]-y[None,:,:]; d=np.sqrt((A**2).sum(-1)); dd=np.where(d>0,d,1)
    c=(n@m.T)*_T[0](d)+np.einsum('ijk,ik->ij',A,n)*np.einsum('ijk,jk->ij',A,m)/dd**2*_T[1](d); return c
def CvU(n,r,R=200.):
    k0,k2=tables(wth(R)); return n*(k0(r)+k2(r))[:,None]     # radial velocity against the sphere's mean flow (Ahat = n)
def CUU(R=200.): return np.sum(_amp*_P*_w*wth(R)**2)/3
def vec(t): return t[0]*unit(t[1],t[2])
def gls(d,X,C):
    from scipy.linalg import cho_factor,cho_solve
    c=cho_factor(C,lower=True); Y=cho_solve(c,X); V=np.linalg.inv(X.T@Y); b=V@(Y.T@d); r=d-X@b
    return b,V,float(-0.5*r@cho_solve(c,r)-np.log(np.diag(c[0])).sum()-0.5*len(d)*np.log(2*np.pi)),r
def mv(d,X,F,n,r,N,R=200.):
    """minimum variance estimate of the mean flow of the ideal sphere R (Peery et al. 2018), blind to the columns of X.
    d = X b - F*(n.v) + noise (mag); returns vector, its error matrix against the true sphere flow, its scatter in an ordinary universe"""
    C=(F[:,None]*F[None])*Cvv(n,r)+N; Q=-F[:,None]*CvU(n,r,R); U=CUU(R)*np.eye(3)
    G=np.hstack([X,-F[:,None]*n]); k=X.shape[1]; T=np.vstack([np.zeros((k,3)),np.eye(3)])
    Ci=np.linalg.inv(C); M=np.linalg.inv(G.T@Ci@G); w=Ci@(Q+G@(M@(T-G.T@Ci@Q)))
    return w.T@d,w.T@C@w-w.T@Q-Q.T@w+U,w.T@C@w,w
