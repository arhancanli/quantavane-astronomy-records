"""Program A: binned profile likelihood after RULE.md. usage: midbh_fit.py stage1|stage2"""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from midbh_df import king_phi,G
b=os.path.expanduser('WORK/'); D=float(os.environ.get('MB_D','5.43')); TAG=os.environ.get('MB_TAG','')
asec=D*1e3*np.pi/180/3600; K=4.74047*D; rng=np.random.default_rng(7)
Ms=np.geomspace(5e3,2e5,22); As=np.array([1e-4,.003,.006,.01,.015,.02,.03,.045,.07,.1,.2,.5,1.]); Mext=[0.,1e5,2.5e5]
VE=[58.,62.,66.,70.]; W0=[5.,6.,7.,8.]; PS=[-.5,-.25,0.,.25]; AA=[.5,1.,2.]
if os.environ.get('MB_GRID')=='wide': VE,W0,PS,AA=[62.,66.,70.],[4.,5.,6.],[-1.,-.75,-.5,-.25],[.05,.15,.5,1.]
Re=np.array([0,.15,.3,.45,.6,.8,1,1.3,1.6,2,2.5,3,3.7,4.5,5.5,7,8.5,10,11.8]); Rm=np.sqrt((Re[1:]**2+Re[:-1]**2)/2)
vf=np.concatenate([np.arange(1,100,2.),np.arange(102.5,300,5.)]); dvf=np.concatenate([np.full(50,2.),np.full(len(vf)-50,5.)])
ve=np.concatenate([np.arange(0,80,4.),np.arange(80,140,6.),np.arange(140,301,16.)]); ve[-1]=300.
ec=np.array([1.0,2.2,4.0]); eb=np.array([1.5,3.0])
off=np.array([(i,j) for i in np.arange(-1.2,1.21,.4) for j in np.arange(-1.2,1.21,.4)]); lp=-(off**2).sum(1)/2
z=np.geomspace(1e-4,40.,170); dz=np.gradient(z)
from scipy.special import ive
KS=[]
for e in ec:   # smear and rebin: S[coarse, fine]
    vo=np.arange(.5,300,1.); A_=(vo[:,None]/e**2)*np.exp(-(vo[:,None]-vf[None,:])**2/2/e**2)*ive(0,vo[:,None]*vf[None,:]/e**2); ix=np.clip(np.searchsorted(ve,vo,side='right')-1,0,len(ve)-2)
    S=np.zeros((len(ve)-1,len(vf))); np.add.at(S,ix,A_); KS.append(S)
class Cl:
    def __init__(s,ves,w0): s.Et=ves**2/2; s.s2=s.Et/w0; s.rK,ph=king_phi(w0,4.1); s.phK=ph*s.s2; s.f0=1-np.exp(-w0)
    def f(s,E,p,A): return np.where(E<0,s.f0*A*(1+np.clip(-E,0,None)/s.s2)**p,np.clip(np.exp(-np.clip(E,0,None)/s.s2)-np.exp(-s.Et/s.s2),0,None))
    def setF(s,p,A):
        s.p,s.A=p,A; s.w=np.concatenate([-np.geomspace(1e-2,3e6,300)[::-1],np.linspace(0,s.Et,200)]); x,wt=np.polynomial.legendre.leggauss(120); vm=np.sqrt(2*(s.Et-s.w))
        s.F=2*np.sum(s.f(s.w[:,None]+(vm[:,None]*(x+1)/2)**2/2,p,A)*wt/2,1)*vm
    def pot(s,r,M,a,mx): return np.interp(r,s.rK,s.phK)-G*M/np.sqrt(r*r+a*a)-G*mx/np.sqrt(r*r+1.85**2)+G*mx/1.85
    def fine(s,M,a,mx,R):
        r=np.hypot(R[:,None]*asec,z[None,:]); ph=s.pot(r,M,a,mx); g=np.interp(ph[:,:,None]+vf**2/2,s.w,s.F,right=0.); n=2*np.pi*vf*np.einsum('rzv,z->rv',g,dz)*dvf; return n/n.sum(1,keepdims=True)
    def pz(s,M,a,mx,R,v2,vz,ez):  # p(vz | v2,R)
        r=np.hypot(R[:,None]*asec,z[None,:]); ph=s.pot(r,M,a,mx); k=np.linspace(-3,3,13); g=np.exp(-k*k/2); g/=g.sum()
        E=ph[:,:,None]+v2**2/2+(vz+k*ez)**2/2; nu=((s.f(E,s.p,s.A)*(E<s.Et))@g)@dz; de=np.interp(ph+v2**2/2,s.w,s.F,right=0.)@dz; return nu/np.maximum(de,1e-300)
def mock(kind,n,q,Bc,epool):
    M,a,mx,beta=dict(point=(3e4,1e-4,0,0),swarm=(3e4,.05,0,0),wide=(5.,1e-4,2.5e5,0),none=(5.,1e-4,0,0),big=(4.5e4,.1,0,0),radial=(3e4,1e-4,0,.3),tang=(3e4,1e-4,0,-.3))[kind]
    c=Cl(62.,6.); c.setF(0.,1.); m=8*n; R=10*np.sqrt(rng.random(m)); Rg=np.array([.02,.1,.2,.35,.5,.75,1,1.4,2,3,4.5,7,10]); T=c.fine(M,a,mx,Rg).cumsum(1); kk=np.abs(np.log(R)[:,None]-np.log(Rg)).argmin(1)
    iv=(T[kk]<rng.random(m)[:,None]).sum(1).clip(0,len(vf)-1); v2=vf[iv]+(rng.random(m)-.5)*dvf[iv]
    r=np.hypot(R[:,None]*asec,z); w=np.interp(c.pot(r,M,a,mx)+v2[:,None]**2/2,c.w,c.F,right=0.)*dz; w=w.cumsum(1); iz=(w<rng.random(m)[:,None]*w[:,-1:]).sum(1).clip(0,len(z)-1); zz=z[iz]
    ph=c.pot(np.hypot(R*asec,zz),M,a,mx); vg=(np.arange(100)+.5)/100*np.sqrt(np.clip(2*(c.Et-ph)-v2**2,0,None))[:,None]; w=c.f(ph[:,None]+v2[:,None]**2/2+vg**2/2,0.,1.).cumsum(1); vz=vg[np.arange(m),(w<rng.random(m)[:,None]*w[:,-1:]).sum(1).clip(0,99)]*rng.choice([-1,1],m); zz=zz*rng.choice([-1,1],m)
    ang=rng.random(m)*2*np.pi; vx,vy=v2*np.cos(ang),v2*np.sin(ang); th=rng.random(m)*2*np.pi; X,Y=R*np.cos(th),R*np.sin(th); keep=np.ones(m,bool)
    if beta:
        px,py=X*asec,Y*asec; L2=(py*vz-zz*vy)**2+(zz*vx-px*vz)**2+(px*vy-py*vx)**2; E=(v2**2+vz**2)/2-G*M/np.hypot(R*asec,zz); xx=np.clip(L2*2*np.abs(E)/(G*M)**2,1e-3,1); wt=np.where(E<0,(1-beta)*xx**(-beta),1.); keep=rng.random(m)<np.clip(wt/6,0,1)
    i=np.where(keep)[0][:n]; X,Y,vx,vy,vz=X[i],Y[i],vx[i],vy[i],vz[i]; e=rng.choice(epool,len(i)); vx=vx+rng.normal(size=len(i))*e; vy=vy+rng.normal(size=len(i))*e
    bg=rng.random(len(i))<q; vb=rng.choice(Bc,bg.sum()); an=rng.random(bg.sum())*6.283; vx[bg]=vb*np.cos(an); vy[bg]=vb*np.sin(an); return X,Y,np.hypot(vx,vy),e,vz
def load(P):
    o=np.load(b+'data/core105.npz'); pr,pd=o['pmra_corrected'],o['pmdec_corrected']; er,ed=o['pmra_corrected_err'],o['pmdec_corrected_err']; e=np.hypot(pr*er,pd*ed)/np.hypot(pr,pd); r=np.hypot(o['x'],o['y'])
    m,c=o['f814w'],o['f625w']-o['f814w']; gb=np.arange(13,26,.5); good=(r>30)&(r<100)&(o['selection_hq_astrometry_and_membership']==1); med=[];sg=[];gm=[]   # colour locus from the ring only
    for x in gb:
        k=good&(m>=x)&(m<x+.5)
        if k.sum()>20: t=np.median(c[k]); med.append(t); sg.append(1.48*np.median(abs(c[k]-t))); gm.append(x+.25)
    CM=np.abs(c-np.interp(m,gm,med))<np.maximum(4*np.interp(m,gm,sg),.08)
    H24=(e<.194)&(o['chi2x']<10)&(o['chi2y']<10)&(o['nused']>=20)&(o['baseline']>=20)&(o['nused']>=.85*o['nfound'])
    k=(H24&CM) if P=='P1' else (o['selection_hq_astrometry']==1); k&=r<76
    return o['ID'][k],o['x'][k],o['y'][k],np.hypot(pr,pd)[k]*K,np.sqrt((er**2+ed**2)/2)[k]*K
def sets():
    ID,x,y,v,e=load('P1'); r=np.hypot(x,y); ring=(r>30)&(r<76); nb=(ring&(v>75)&(v<300)).sum(); q0=nb/(np.pi*4876)/((ring).sum()/(np.pi*4876))*225/225; Bc=v[ring&(v>75)&(v<300)]
    S=[]; c=(r<10); S.append(('REAL_P1',x[c],y[c],v[c],e[c],None)); I2,x2,y2,v2,e2=load('P2'); c2=np.hypot(x2,y2)<10; S.append(('REAL_P2',x2[c2],y2[c2],v2[c2],e2[c2],None))
    for rad,n in ((25,7),(45,14),(65,20)):
        for j in range(n):
            t=2*np.pi*(j+.5)/n; X,Y=x-rad*np.cos(t),y-rad*np.sin(t); c=np.hypot(X,Y)<10; S.append(('FAKE_%d_%d'%(rad,j),X[c],Y[c],v[c],e[c],None))
    n=(r<10).sum(); ep=e[ring]
    for k,m in (('point',12),('swarm',10),('wide',5),('none',5),('radial',8),('tang',8)):
        for j in range(m): X,Y,V,E,vz=mock(k,n,q0,Bc,ep); S.append(('MOCK_%s_%d'%(k,j),X,Y,V,E,vz))
    for j in range(12 if os.environ.get('MB_PICK')=='big' else 0): X,Y,V,E,vz=mock('big',n,q0,Bc,ep); S.append(('MOCK_big_%d'%j,X,Y,V,E,vz))
    # background per coarse v bin: flat below 75 at the level that keeps density, measured above
    h=np.histogram(Bc,ve)[0].astype(float); B=np.convolve(np.pad(h/np.diff(ve),1,mode='edge'),[.25,.5,.25],'valid')*np.diff(ve); lo=ve[:-1]<75; B[lo]=h.sum()/225*np.diff(ve)[lo]; q=q0*B.sum()/h.sum(); return S,B/B.sum(),q
def counts(S):
    nv=len(ve)-1; C=np.zeros((len(S)*len(off),(len(Re)-1)*3*nv),np.float32)
    for i,s in enumerate(S):
        ie=np.searchsorted(eb,s[4]); iv=np.clip(np.searchsorted(ve,s[3],side='right')-1,0,nv-1); ok=s[3]<300
        for j,o in enumerate(off):
            ir=np.clip(np.searchsorted(Re,np.hypot(s[1]-o[0],s[2]-o[1]),side='right')-1,0,len(Re)-2); np.add.at(C[i*len(off)+j],((ir*3+ie)*nv+iv)[ok],1.)
    return C
def probs(c,M,a,mx,B,q): T=c.fine(M,a,mx,Rm); return np.stack([(1-q)*(T@k.T)+q*B for k in KS],1).reshape(-1)
if __name__=='__main__':
    t0=time.time(); test='test' in sys.argv; S,B,q=sets(); C=counts(S); names=[s[0] for s in S]; print('ring fast v>75 per arcsec2 %.5f'%0 if 0 else 'sets',len(S),'stars real P1 %d P2 %d'%(len(S[0][1]),len(S[1][1])),'background share %.5f'%q,'fake sizes',np.percentile([len(s[1]) for s in S if s[0][:4]=='FAKE'],[0,50,100]),flush=True)
    t1=time.time(); lam=[(0.,1e-4)]+[(M,a) for M in Ms for a in As]; nS,nO=len(S),len(off)
    Pf=np.full((nS,3,len(lam)),-1e30); full=[]  # profile over cluster, p, A, centre
    arg=np.zeros((nS,3,len(lam),2),int); nz=[(v_,w_,p_,A_) for v_ in VE for w_ in W0 for p_ in PS for A_ in AA]; cl=None
    for i,(v_,w_,p_,A_) in enumerate(nz):
        if test and i>=2: print('test time per nuisance set %.1f s'%((time.time()-t1)/2)); sys.exit()
        if cl is None or (v_,w_)!=key: cl=Cl(v_,w_); key=(v_,w_)
        cl.setF(p_,A_)
        for im,mx in enumerate(Mext):
            Pm=np.stack([probs(cl,M,a,mx,B,q) for M,a in lam]).astype(np.float32); L=(C@np.log(np.maximum(Pm,1e-12)).T).reshape(nS,nO,-1)+lp[None,:,None]
            m=L.max(1); g=m>Pf[:,im]; Pf[:,im][g]=m[g]; arg[:,im,:,0][g]=i; arg[:,im,:,1][g]=L.argmax(1)[g]
        if i%24==23: print('nuisance %d/%d %.0f s'%(i+1,len(nz),time.time()-t0),flush=True)
        if i%24==23 or i==len(nz)-1: np.savez(b+'results/stage1%s.npz'%TAG,Pf=Pf,arg=arg,names=names,lam=np.array(lam),nz=np.array(nz),off=off,q=q,B=B,done=i+1)
    print('RESULT stage1 done %d nuisance sets, %.0f s'%(len(nz),time.time()-t0))
