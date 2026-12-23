"""Own model for Gaia DR4 epoch astrometry (along-scan positions). Everything linear except P, e, phase, which sit on a fixed grid,
so that real data, shuffled data and injected planets all go through exactly the same search.
w = da sin(psi) + dd cos(psi) + plx*PF + mua t sin(psi) + mud t cos(psi) [+ ax t^2/2 sin + ay t^2/2 cos] + (B X + G Y) sin(psi) + (A X + F Y) cos(psi)"""
import numpy as np, csv, sys, os
csv.field_size_limit(10**8)
D='../data/'
YR=365.25*86400e9; T0=(2457936.0-2455197.5)*86400e9   # ns from 2010-01-01 to J2017.5 (TCB)
MJ=1/1047.57
def arr(s,b=False):
    s=s.strip().strip('"').strip('()[]{}')
    if not s or s.lower()=='nan': return None
    v=s.replace(',',' ').split()
    return np.array([x.lower() in('true','t','1') for x in v]) if b else np.array([float(x) if x.lower() not in('nan','null','none') else np.nan for x in v])
def load(sid,sub='ea/'):
    """one row per field-of-view transit: weighted mean over the CCDs that the Gaia team's own solution used. Time from the transit number (checked: 0.24 s rms against the archive's TCB times)"""
    z=np.load(D+sub+'%s.npz'%sid,allow_pickle=True); out=[]
    for i,k in enumerate(z['transit_id'].astype(np.int64)):
        w,e,u,psi=[np.asarray(z[x][i],float) for x in('centroid_pos_al','centroid_pos_error_al','used_by_agis_al','scan_pos_angle')]
        ok=(u>0)&np.isfinite(w)&np.isfinite(e)&(e>0)&np.isfinite(psi)
        if ok.sum()<2: continue
        q=1/e[ok]**2; p=np.radians(psi[ok]); a=np.arctan2((q*np.sin(p)).sum(),(q*np.cos(p)).sum()); t=(int(k)>>17)*204800*1.00000001+0.1206873e18
        out.append(((t+float(z['obs_time_bary_corr'][i])-T0)/YR,a,float(z['parallax_factor_al'][i]),np.average(w[ok],weights=q),q.sum()**-.5,ok.sum()))
    x=np.array(sorted(out)); return dict(t=x[:,0],psi=x[:,1],pf=x[:,2],w=x[:,3],e=x[:,4],n=x[:,5],g=float(z['g_mag'][0]) if 'g_mag' in z else np.nan,nu=float(z['nu_eff'][0]) if 'nu_eff' in z else np.nan)
def base(S,k=5):
    s,c,t=np.sin(S['psi']),np.cos(S['psi']),S['t']; B=[s,c,S['pf'],t*s,t*c]
    if 'T' in S: B+=[S['T']]
    if 'cf' in S: B+=[S['cf']]
    if k>=7: B+=[t*t/2*s,t*t/2*c]
    if k>=9: B+=[t**3/6*s,t**3/6*c]
    return np.array(B).T
def kep(t,P,e,ph):
    M=2*np.pi*(t/P-ph); E=M+e*np.sin(M)
    for _ in range(12): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)
ECC=[(0.,1)]+[(.3,6)]+[(.6,10)]+[(.8,14)]
def grid(pmin=30.,pmax=4000.,T=5.5,os_=5):
    f=np.arange(1/pmax,1/pmin,1/(os_*T*365.25)); G=[(365.25/x,e,j/n) for x in f*365.25*1. for e,n in ECC for j in range(n)] if False else [(1/(x*365.25),e,j/n) for x in f for e,n in ECC for j in range(n)]
    return np.array(G)   # P in years, e, phase
G0=grid()
class Star:
    def __init__(s,S,k=1.0,nb=5,G=G0):
        s.S,s.sig,s.G=S,S['e']*k,G; s.set(nb)
    def set(s,nb):
        s.nb=nb; W=1/s.sig[:,None]; s.B=base(s.S,nb)*W; s.Q,s.R=np.linalg.qr(s.B); s.y=s.S['w']/s.sig
        sn,cs,t=np.sin(s.S['psi']),np.cos(s.S['psi']),s.S['t']; N=len(s.G); O=np.empty((N,4,len(t)),np.float32)
        for i in range(0,N,2000):
            g=s.G[i:i+2000]; X,Y=kep(t[None],g[:,0:1],g[:,1:2],g[:,2:3]); O[i:i+2000]=np.stack([X*sn,Y*sn,X*cs,Y*cs],1)/s.sig
        O-=np.einsum('gkn,na,ma->gkm',O,s.Q,s.Q,optimize=True).astype(np.float32)
        # orthonormal basis of the four orbit columns after removal of the base columns
        H=np.einsum('gkn,gln->gkl',O,O).astype(float); w,V=np.linalg.eigh(H); g=w>1e-4*w[:,-1:]; s.w=np.where(g,w,np.inf)
        s.O=np.einsum('gkl,gkn->gln',(V/np.sqrt(s.w)[:,None,:]).astype(np.float32),O); s.V=V
    def res(s,y): return y-s.Q@(s.Q.T@y)          # normalised residuals of the base model
    def search(s,r):
        """r: (n,) or (m,n) normalised residuals; returns best grid index and delta chi2"""
        r=np.atleast_2d(r).astype(np.float32); m=len(r); best=np.zeros(m); arg=np.zeros(m,int)
        for i in range(0,len(s.G),1500):
            c=np.einsum('gkn,mn->gkm',s.O[i:i+1500],r,optimize=True); d=(c*c).sum(1); j=d.argmax(0); v=d[j,np.arange(m)]; u=v>best; best[u]=v[u]; arg[u]=j[u]+i
        return arg,best
    def orbit(s,j,r):
        """Thiele-Innes constants at grid point j from residuals r"""
        c=s.O[j]@r; x=s.V[j]@(c/np.sqrt(s.w[j])); return x   # B,G,A,F
def a0(x):
    B,G,A,F=x; u=(A*A+B*B+F*F+G*G)/2; v=A*G-B*F; return np.sqrt(u+np.sqrt(max(u*u-v*v,0)))
def incl(x):
    B,G,A,F=x; u=(A*A+B*B+F*F+G*G)/2; v=A*G-B*F; return np.degrees(np.arccos(np.clip(v/a0(x)**2,-1,1)))
def mass(a_mas,plx,P,M=.62):
    f=(a_mas/plx)**3/P**2; m=1e-3
    for _ in range(300): m=(f*(M+m)**2)**(1/3)
    return m/MJ
def wob(t,psi,P,e,ph,m,plx,rng=None,ci=None,om=None,Om=None,M=.62):
    """along-scan wobble (mas) of a star of M suns by a dark companion of m Jupiter masses"""
    m*=MJ; a=(P*P*(M+m))**(1/3)*m/(M+m)*plx; X,Y=kep(t,P,e,ph)
    A=a*(np.cos(om)*np.cos(Om)-np.sin(om)*np.sin(Om)*ci); B=a*(np.cos(om)*np.sin(Om)+np.sin(om)*np.cos(Om)*ci)
    F=a*(-np.sin(om)*np.cos(Om)-np.cos(om)*np.sin(Om)*ci); G=a*(-np.sin(om)*np.sin(Om)+np.cos(om)*np.cos(Om)*ci)
    return (B*X+G*Y)*np.sin(psi)+(A*X+F*Y)*np.cos(psi)
