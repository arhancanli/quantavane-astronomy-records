"""Clear, isothermal, well-mixed atmosphere of TRAPPIST-1 e (or any planet) in transmission, 2.7-5.2 um. Own line-by-line opacities (HITRAN lists of the life lane, read only)."""
import numpy as np, os
from scipy.special import wofz
H='data/hitran/'; R0=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'
kB,u,G=1.380649e-23,1.66053907e-27,6.6743e-11; RE,ME,RS=6.371e6,5.972e24,6.957e8; C2=1.4387769
GR=np.arange(1900,3750,.002); LP=np.array([-6,-5,-4,-3,-2,-1,0,1.]); MW=dict(CO2=44.01,CH4=16.04,H2O=18.015,N2=28.0)
def lbl(f,m,T,p,rot):
    a=[(float(l[3:15]),float(l[15:25]),float(l[35:40]),float(l[45:55]),float(l[55:59])) for l in open(H+f) if len(l)>=60]; nu,S,g,E,n=np.array(a).T
    S=S*(296/T)**rot*np.exp(-C2*E*(1/T-1/296))*(1-np.exp(-C2*nu/T))/(1-np.exp(-C2*nu/296)); dv=.002; hist=np.zeros(len(GR)); i=np.round((nu-GR[0])/dv).astype(int); ok=(i>=0)&(i<len(GR)); np.add.at(hist,i[ok],S[ok])
    gm=np.average(g*(296/T)**n,weights=S)*p; out=np.zeros(len(GR)); seg=int(100/dv); h=int(25/dv)
    for a in range(0,len(GR),seg):
        b=min(a+seg,len(GR)); nu0=GR[(a+b)//2]; sD=nu0/2.99792458e8*np.sqrt(kB*T/(m*u)); x=np.arange(-h,h+1)*dv
        k=np.real(wofz((x+1j*gm)/(sD*np.sqrt(2))))/(sD*np.sqrt(2*np.pi)); k/=max(1,k.sum()*dv); N=b-a+2*h; L=1<<int(np.ceil(np.log2(N+1)))
        c=np.fft.irfft(np.fft.rfft(hist[a:b],L)*np.fft.rfft(k,L),L)[:N]; lo=a-h; s0=max(0,-lo); e=min(N,len(GR)-lo); out[lo+s0:lo+e]+=c[s0:e]
    return np.maximum(out,1e-32)
def tables(T=250):
    f=R0+f'data/xs_{T}.npz'
    if os.path.exists(f): z=np.load(f); return {k:z[k] for k in z.files}
    rs=np.random.default_rng(1); ix=np.sort(rs.choice(len(GR),60000,replace=False)); X={'nu':GR[ix]}
    for b,fn,r in (('CO2','co2_nir.par',1.0),('CH4','ch4_nir.par',1.5),('H2O','h2o_nir.par',1.5)): X[b]=np.log(np.array([lbl(fn,MW[b],T,10**p,r)[ix] for p in LP])).astype(np.float32)
    np.savez(f,**X); return X
PL=dict(e=dict(R=.920,M=.692,S=.1192),c=dict(R=1.097,M=1.308,S=.1192),b=dict(R=1.116,M=1.374,S=.1192),lhsb=dict(R=1.730,M=5.60,S=.2159))
def depth(X,mix,Ps,T=250,pl='e',nl=80,cloud=None):
    """mix: volume fractions; rest N2. Ps bar = pressure of the opaque surface or cloud top. returns nu, extra depth in ppm over the bare disc at Ps"""
    q=PL[pl]; Rp,Rs,g=q['R']*RE,q['S']*RS,G*q['M']*ME/(q['R']*RE)**2; f=dict(mix); f['N2']=max(0,1-sum(mix.values())); mu=sum(f[k]*MW[k] for k in f); H0=kB*T/(mu*u*g)
    lp=np.linspace(np.log10(Ps),min(-8,np.log10(Ps)-3),nl+1); z=H0*np.log(10**(lp[0]-lp)); z=z/(1-z/Rp); r=Rp+z; pm=10**((lp[1:]+lp[:-1])/2); n=pm*1e5/(kB*T)*1e-6
    k=np.zeros((nl,len(X['nu'])))
    for b in mix:
        if mix[b]<=0: continue
        t=np.clip(np.log10(pm),LP[0],LP[-1]); j=np.minimum(np.searchsorted(LP,t,side='right')-1,len(LP)-2); w=(t-LP[j])[:,None]; k+=mix[b]*n[:,None]*np.exp(X[b][j]*(1-w)+X[b][j+1]*w)
    b_=(r[1:]+r[:-1])/2; L=np.zeros((nl,nl))
    for i in range(nl): s=np.sqrt(np.maximum(r**2-b_[i]**2,0)); L[i]=2*(s[1:]-s[:-1])
    tau=(L*100)@k; return X['nu'],1e6*((1-np.exp(-tau))*(2*b_*np.diff(r))[:,None]).sum(0)/Rs**2
def bins(nu,d,edges):
    w=1e4/nu; return np.array([d[(w>=a)&(w<b)].mean() for a,b in zip(edges[:-1],edges[1:])])
if __name__=='__main__':
    import time; t=time.time(); X=tables(); print('tables',round(time.time()-t),'s')
    ed=np.arange(2.7,5.21,.1); q=PL['e']; print('scale height N2 km',round(kB*250/(28*u*G*q['M']*ME/(q['R']*RE)**2)/1e3,2))
    for m in ({'CO2':1.},{'CO2':.01},{'CO2':4e-4},{'CH4':.01},{'CO2':.01,'CH4':.001,'H2O':1e-4}): print(m,'1 bar',np.round(bins(*depth(X,m,1.),ed)).astype(int))
