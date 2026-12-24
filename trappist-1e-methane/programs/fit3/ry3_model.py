"""Referee's own transmission model for planet e: own path integral, N2-N2 absorption, floor set by refraction, optional adiabat below a 200 K stratosphere. Molecular cross-sections: the lane's line-by-line tables (HITRAN; 200, 250, 300 K)."""
import numpy as np,os
R0=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'
k_B,amu,G=1.380649e-23,1.66053907e-27,6.6743e-11; RP=.920*6.371e6; MP=.692*5.972e24; RS=.1192*6.957e8; g0=G*MP/RP**2; AMG=2.6867e25; LPT=np.array([-6,-5,-4,-3,-2,-1,0,1.]); MU=dict(CO2=44.01,CH4=16.04,H2O=18.015)
TB={T:np.load(R0+f'data/xsw_{T}.npz') for T in (200,250,300)}; NU=TB[250]['nu']; assert all(np.array_equal(TB[T]['nu'],NU) for T in TB); XS={(T,g):TB[T][g] for T in TB for g in MU}
def cia(nu):  # cm-1 amagat-2; N2 fundamental near 2330 and first overtone near 4630 cm-1, approximate heights and widths (stated in the report)
    f=lambda c,h,w: h*np.exp(-np.log(2)*np.minimum(((nu-c)/w)**2,1+abs(nu-c)/w*1.2)) ; return f(2330.,1.7e-6,75.)+f(4630.,1e-8,75.)
def spec(mix,ps,T=250.,ad=False,physics=True,edges=np.arange(1.65,5.1501,.1),nl=140):
    x=dict(mix); xn=1-sum(x.values()); mu=sum(x[q]*MU[q] for q in x)+xn*28.014; lp=np.linspace(np.log(ps),np.log(1e-8),nl+1); p=np.exp(lp); Tz=np.maximum(200.,280*(p/ps)**.286) if ad else np.full(nl+1,float(T)); r=np.zeros(nl+1); r[0]=0
    for i in range(nl): Tm=.5*(Tz[i]+Tz[i+1]); g=g0*(RP/(RP+r[i]))**2; r[i+1]=r[i]+k_B*Tm/(mu*amu*g)*(lp[i]-lp[i+1])
    H=k_B*Tz[0]/(mu*amu*g0); floor=0.
    pm=np.sqrt(p[1:]*p[:-1]); Tm=.5*(Tz[1:]+Tz[:-1]); n=pm*1e5/(k_B*Tm); rho=n/AMG
    if physics: bend=(xn+1.5*(1-xn))*2.98e-4*rho*np.sqrt(2*np.pi*RP/H); blocked=bend>1/52.855
    else: blocked=np.zeros(nl,bool)
    K=np.zeros((nl,len(NU)))
    for i in range(nl):
        t=np.clip(np.log10(pm[i]),-6,1); j=min(int(np.searchsorted(LPT,t,side='right'))-1,6); w=t-LPT[j]; TT=np.clip(Tm[i],200,300); a=200 if TT<250 else 250; v=(TT-a)/50
        for q in x: X=lambda T0: XS[T0,q][j]*(1-w)+XS[T0,q][j+1]*w; K[i]+=x[q]*n[i]*1e-4*np.exp(X(a)*(1-v)+X(a+50)*v if v>0 else X(a))   # cm2 -> m2
        if physics: K[i]+=cia(NU)*(xn*rho[i])**2*100
    b=RP+.5*(r[1:]+r[:-1]); e=RP+r; L=np.array([2*np.diff(np.sqrt(np.maximum(e**2-bb**2,0))) for bb in b]); tau=L@K; ab=1-np.exp(-tau); ab[blocked]=1.; d=1e6*(2*b*np.diff(e))@ab/RS**2; wl=1e4/NU
    return np.array([d[(wl>=a)&(wl<c)].mean() for a,c in zip(edges[:-1],edges[1:])]),dict(H=H/1e3,mu=mu,floor=float(pm[blocked].min()) if blocked.any() else None)
