"""(c): orbits +-1 Gyr in Milky Way + moving LMC, test particles; thickness of the plane against today and against random directions of motion."""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/satplane_orbit.py
from satplane_model import *
from scipy.special import erf
GN=4.30091e-6; KM=1.0227121e-3   # kpc/Myr per km/s
rng=np.random.default_rng(11); MODE='P'
t=json.load(open('data/pm_dr4_delpino.json')); D4={k:([v['pmra'],v['pmdec']],cov(v['e1'],v['e2'],v['rho'])) for k,v in t.items()}
D4['lmc']=([1.843,0.347],cov(.006,.015,0)); D4['sagittarius_1']=([-2.679,-1.394],cov(.003,.003,0)); D4['smc']=([.663,-1.243],cov(.03,.03,0))
SK={d['key']:dict(d) for d in S}; SK['smc'].update(ra=12.75,dec=-73.12); SK['lmc'].update(ra=80.98,dec=-69.30)
def mw(M200,c):
    R=(M200*GN*2/(200*(0.0677**2)*1.0))**(1/3)*1.0  # H0=67.7 km/s/Mpc -> 0.0677 km/s/kpc : M=100 H^2 R^3/G
    rs=R/c; m0=M200/(np.log(1+c)-c/(1+c))
    def a(x):
        r=np.sqrt((x**2).sum(-1))+1e-6; Mh=m0*(np.log(1+r/rs)-r/(r+rs))
        ah=-GN*Mh[...,None]*x/r[...,None]**3; ab=-GN*5e9*x/(r*(r+0.6)**2)[...,None]
        Rz=np.sqrt(x[...,2]**2+0.28**2); den=(x[...,0]**2+x[...,1]**2+(3+Rz)**2)**1.5
        ad=-GN*6e10*np.stack([x[...,0],x[...,1],x[...,2]*(3+Rz)/Rz],-1)/den[...,None]; return ah+ab+ad
    def rho(r): return m0/(4*np.pi*r*(r+rs)**2)
    return a,rho,R
def run(x,v,xl,vl,M200,c,ML,T=1000,dt=2.0,sgn=1):
    """x (n,3) kpc, v km/s, LMC xl,vl; leapfrog; returns positions every 50 Myr, frame of the Galactic centre"""
    a,rho,_=mw(M200,c); aL=17.14*(ML/1.5e11)**.6 if ML else 1.
    lm=lambda d:-GN*ML*d/(np.sqrt((d**2).sum(-1))*(np.sqrt((d**2).sum(-1))+aL)**2+1e-9)[...,None]
    def acc(x,xl,vl):
        r=np.linalg.norm(xl); V=np.linalg.norm(vl); X=V/(np.sqrt(2)*130.); lnL=max(0,np.log(r/(1.4*aL))) if ML else 0
        df=-4*np.pi*GN**2*ML*rho(r)*lnL/V**3*(erf(X)-2*X/np.sqrt(np.pi)*np.exp(-X*X))*vl if ML else 0
        ref=lm(-xl) if ML else np.zeros(3)      # pull of the LMC on the Galactic centre
        return a(x)+(lm(x-xl) if ML else 0)-ref, a(xl)+df-ref
    h=dt*KM*sgn; hv=dt*sgn*KM; out=[x.copy()];outv=[v.copy()]; x,v,xl,vl=x.copy(),v.copy(),xl.copy(),vl.copy(); lt=[xl.copy()]
    ax,al=acc(x,xl,vl)     # km^2/s^2/kpc ; times Myr -> km/s : 1 km^2/s^2/kpc * Myr = KM km/s
    for i in range(int(T/dt)):
        v+=ax*hv/2; vl+=al*hv/2; x+=v*h; xl+=vl*h; ax,al=acc(x,xl,vl); v+=ax*hv/2; vl+=al*hv/2
        if (i+1)%int(50/dt)==0: out.append(x.copy());outv.append(v.copy());lt.append(xl.copy())
    return np.array(out),np.array(outv),np.array(lt)
def thick(X):
    """X (...,nsat,3) -> rms height about the best plane through their centroid, c/a"""
    Y=X-X.mean(-2,keepdims=True); w=np.linalg.eigvalsh(np.einsum('...ni,...nj->...ij',Y,Y)/X.shape[-2]); return np.sqrt(w[...,0]),np.sqrt(w[...,0]/w[...,2])
if __name__=='__main__':
    E=json.load(open('data/eval_P35.json')); mem=[i['key'] for i in E['I4'] if i['co']+i['ct']>.5]; clas=['lmc','smc','sagittarius_1','fornax_1','sculptor_1','leo_1','leo_2','carina_1','sextans_1','draco_1','ursa_minor_1']
    allk=[i['key'] for i in E['I4']]+['smc']; ND=60; print('members of the plane (non-LMC family):',len(mem),mem)
    a,_,R=mw(1.24e12,10); print('R200 %.0f kpc, vcirc(8.122) %.0f km/s, vcirc(50) %.0f'%(R,np.sqrt(-a(np.array([8.122,0,0.]))[0]*8.122),np.sqrt(-a(np.array([50.,0,0]))[0]*50)))
    P0,V0=[],[]
    for k in allk:
        d=SK[k]; p,D,v=draw(rng,d,*D4[k],ND); X,V=gal(d['ra'],d['dec'],D,p[:,0],p[:,1],v); P0.append(X);V0.append(V)
    P0,V0=np.array(P0),np.array(V0); il=allk.index('lmc'); xl,vl=P0[il].mean(0),V0[il].mean(0); print('LMC now',xl.round(1),vl.round(0))
    # control: turn the tangential velocity by a random angle
    rh=P0/np.linalg.norm(P0,axis=2)[...,None]; vr=(V0*rh).sum(2)[...,None]*rh; vt=V0-vr; ph=rng.random(vt.shape[:2])[...,None]*2*np.pi; VC=vr+vt*np.cos(ph)+np.cross(rh,vt)*np.sin(ph)
    res={}
    for nm,M2,c,ML in(('MW1.24+LMC',1.24e12,10,1.5e11),('MW0.9+LMC',.9e12,11,1.5e11),('MW1.24 no LMC',1.24e12,10,0.)):
        for lab,VV in(('real',V0),('control',VC)):
            tr={}
            for sg in(1,-1):
                o,ov,lt=run(P0.reshape(-1,3),VV.reshape(-1,3),xl,vl,M2,c,ML,sgn=sg); o=o.reshape(len(o),*P0.shape); 
                if lab=='control' : pass
                tr[sg]=o
                if lab=='real':
                    L0=np.cross(o[0],V0); L1=np.cross(o[-1],ov[-1].reshape(V0.shape)); u=lambda q:q/np.linalg.norm(q,axis=-1)[...,None]; turn=np.degrees(np.arccos(np.clip((u(L0)*u(L1)).sum(-1),-1,1)))
                    res[nm,sg,'turn']=np.median(turn,1); res[nm,sg,'lmc']=lt
                    cosn=(u(L1)@n0); res[nm,sg,'incone']=float((np.abs(cosn[[allk.index(k) for k in mem]])>.8).mean())
            for snm,ks in(('members',mem),('classical 11',clas)):
                ii=[allk.index(k) for k in ks]
                for sg in(1,-1):
                    h,ca=thick(np.moveaxis(tr[sg][:,ii],1,2)); f=h/h[0]; mf=np.median(f[1:],0)     # per draw, median over the time span
                    res[nm,sg,lab,snm]=(np.median(h,1),np.median(ca,1),mf)
        for snm in('members','classical 11'):
            for sg in(1,-1):
                r,c_=res[nm,sg,'real',snm],res[nm,sg,'control',snm]
                print('%-14s %-12s %s: today %.1f kpc c/a %.2f | height/today median over 1 Gyr %.2f (%.2f-%.2f), at 0.5 Gyr %.2f, at 1 Gyr %.2f; c/a at 0.5 %.2f at 1 %.2f | control %.2f (5%% point %.2f), share of control below real %.2f'%(nm,snm,'+1' if sg>0 else '-1',r[0][0],r[1][0],np.median(r[2]),*np.percentile(r[2],[16,84]),r[0][10]/r[0][0],r[0][20]/r[0][0],r[1][10],r[1][20],np.median(c_[2]),np.percentile(c_[2],5),(c_[2]<np.median(r[2])).mean()))
        print('   poles of the members still in the cones after +1 Gyr %.2f, before -1 Gyr %.2f; median turn of pole (+1 Gyr):'%(res[nm,1,'incone'],res[nm,-1,'incone']),{k:int(res[nm,1,'turn'][allk.index(k)]) for k in mem})
    np.savez('data/orbit.npz',**{'|'.join(map(str,k)):np.array(v,dtype=object) if isinstance(v,tuple) else v for k,v in res.items()},allk=allk,mem=mem)
