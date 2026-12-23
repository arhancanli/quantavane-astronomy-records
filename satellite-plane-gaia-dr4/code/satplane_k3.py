"""control k3: planes and isotropy injected into the faint set with the real DR4 errors; uses the second program"""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/satplane_k3.py
sys.argv=['x','P','0']+sys.argv[1:]
exec(open('code/satplane_second.py').read())
rng=np.random.default_rng(77); F=[s for s in H4 if s.f]; lwc=sum(s.g3 for s in H3 if not s.f); lwc=lwc-lwc.max(); lwc-=np.log(np.exp(lwc).sum())
def one(f,ka,c,co):
    T=0;N=0
    for s in F:
        Ak_=2*ka/(1-np.exp(-2*ka)); w=f*Ak_*(c*np.exp(ka*(s.cos-1))+(1-c)*np.exp(-ka*(s.cos+1)))+1-f; ph=phi[rng.choice(NPH,p=w/w.sum())]; v=np.abs(np.hypot(*rng.normal(0,SIG,2)))*np.array([np.cos(ph),np.sin(ph)])
        m=np.linalg.solve(s.A,v-s.b*s.v0-s.c)+rng.multivariate_normal([0,0],m4[s.key][1]); g=ring(s,m,m4[s.key][1]); T=T+grid(s,g); N+=g[s.cos>=.8].sum()
    p=np.exp(T-T.max()); cum=np.cumsum(p.sum((1,2)))/p.sum(); return L(T),LW(lwc,T),np.interp(.5,cum,ff),np.interp(.975,cum,ff),N
T=sum(s.g4 for s in F); print('observed faint: ln B %.2f, ln B(classical plane) %.2f'%(L(T),LW(lwc,T)))
for nm,a in(('isotropic',(0,20,.8,0)),('f=0.3 k=20',(.3,20,.8,0)),('f=0.6 k=30 c=0.8 (classical)',(.6,30,.8,0))):
    R=np.array([one(*a) for _ in range(400)]); print('%-30s ln B median %.2f, share > 2.3 %.3f, share <= observed %.3f | ln B(classical plane) median %.2f, share <= observed %.3f | f median %.2f | +cone %.1f +- %.1f'%(nm,np.median(R[:,0]),(R[:,0]>2.3).mean(),(R[:,0]<=L(T)).mean(),np.median(R[:,1]),(R[:,1]<=LW(lwc,T)).mean(),np.median(R[:,2]),R[:,4].mean(),R[:,4].std()))
