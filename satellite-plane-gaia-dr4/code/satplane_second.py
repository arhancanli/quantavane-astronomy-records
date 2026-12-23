"""program 2: second program for (a3),(b): written apart from satplane_lib/model/eval. astropy frames, linear-Gaussian velocities, quadrature on the ring of directions (no Monte Carlo in the likelihood).
argument: P or O ; number of simulations ; optional variations"""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/satplane_second.py
import sys,json,csv,numpy as np,astropy.units as u
from astropy.coordinates import SkyCoord,Galactocentric,CartesianDifferential,ICRS,Galactic
from scipy.special import i0e
MODE=sys.argv[1]; NS=int(sys.argv[2]); opt=dict(a.split('=') for a in sys.argv[3:])
SYS=float(opt.get('sys3',0.023)); SIG=float(opt.get('sig',140)); NL,NB=[float(x) for x in opt.get('normal','169.3,-2.8').split(',')]; DROP=opt.get('drop','').split(',')
GC=Galactocentric(galcen_distance=8.122*u.kpc,z_sun=20.8*u.pc,galcen_v_sun=CartesianDifferential([12.9,245.6,7.78]*u.km/u.s),roll=0*u.deg)
rows=[d for d in json.load(open('data/sample_dr3.json')) if (d['grp'] in('classical','faint') or (d['grp']=='LMCsat' and opt.get('lmcfam') and d['key'] in('carina_2','carina_3','horologium_1','hydrus_1','phoenix_2','reticulum_2'))) and d['key']!='smc' and d['dgc']<=300 and d['pmra']==d['pmra'] and d['key'] not in DROP]
rows=[d for d in rows if d['v']==d['v'] or d['dgc']>60]
NEW=json.load(open('data/new_galaxies.json')) if opt.get('new') else []; rows+=NEW   # galaxies announced after the rule was written
def C(a,b,r): return np.array([[a*a,a*b*r],[a*b*r,b*b]])
if MODE=='P':
    t=json.load(open('data/pm_dr4_delpino.json')); m4={k:([v['pmra'],v['pmdec']],C(v['e1'],v['e2'],v['rho'])) for k,v in t.items()}; m3={d['key']:([d['pmra'],d['pmdec']],C(d['epmra'],d['epmdec'],d['rho'])+SYS**2*np.eye(2)) for d in rows if 'epmra' in d}
else:
    m3,m4={}, {}
    for l in open('data/pm_own_good.jsonl'):
        r=json.loads(l); (m3 if r['rel']=='gaiadr3' else m4)[r['key']]=([r['pmra'],r['pmdec']],C(r['e1'],r['e2'],r['rho'])+(SYS if r['rel']=='gaiadr3' else .004)**2*np.eye(2))
    for d in rows:
        if d['key'] in('lmc','sagittarius_1'): m3[d['key']]=([d['pmra'],d['pmdec']],C(d['epmra'],d['epmdec'],d['rho'])+SYS**2*np.eye(2))
for d in NEW: m4[d['key']]=([d['pmra4'],d['pmdec4']],C(d['e1'],d['e2'],0.))
m4['lmc']=([1.843,.347],C(.006,.015,0)); m4['sagittarius_1']=([-2.679,-1.394],C(.003,.003,0))
if opt.get('next'):   # forecast: the DR4 motions become the starting point, errors shrink by the given factor (values of the next release unknown: only the power is meant)
    q_=float(opt['next']); m3=dict(m4); m4={k:(v[0],v[1]/q_**2+4e-6*np.eye(2)) for k,v in m3.items()}
def phase(d,a,b,v):
    c=SkyCoord(ra=d['ra']*u.deg,dec=d['dec']*u.deg,distance=d['D']*u.kpc,pm_ra_cosdec=a*u.mas/u.yr,pm_dec=b*u.mas/u.yr,radial_velocity=v*u.km/u.s).transform_to(GC)
    return np.array([c.x.value,c.y.value,c.z.value]),np.array([c.v_x.to_value(u.km/u.s),c.v_y.to_value(u.km/u.s),c.v_z.to_value(u.km/u.s)])
nn=SkyCoord(l=NL*u.deg,b=NB*u.deg,frame='galactic'); nhat=np.array([np.cos(nn.b.rad)*np.cos(nn.l.rad),np.cos(nn.b.rad)*np.sin(nn.l.rad),np.sin(nn.b.rad)])
NPH=240; phi=(np.arange(NPH)+.5)*2*np.pi/NPH; kap=np.exp(np.linspace(np.log(2),np.log(100),18)); ff=np.arange(40)*.025; cc=np.linspace(0,1,21)
class Sat: pass
Q=[]
for d in rows:
    s=Sat(); s.d=d; z=np.zeros(2); v0=d['v'] if d['v']==d['v'] else 0.
    X,V0=phase(d,0,0,0); _,Va=phase(d,1,0,0); _,Vb=phase(d,0,1,0); _,Vc=phase(d,0,0,1)
    r=X/np.linalg.norm(X); e1=nhat-(nhat@r)*r; s.s=np.linalg.norm(e1); w=e1/s.s     # pole nearest to the normal
    # pole p(phi)=cos phi w + sin phi (r x w); L=X x v so v_tan direction = p x r
    q1=np.cross(w,r); q2=np.cross(np.cross(r,w),r); T=np.array([q1,q2]); s.A=T@np.array([Va-V0,Vb-V0]).T; s.b=T@(Vc-V0); s.c=T@V0
    if d['v']!=d['v']:   # zero in the Galactic rest frame +-120
        los=(Vc-V0)/np.linalg.norm(Vc-V0); v0=-(V0@los); ev=120.
    else: ev=d['ev'] if d['ev']==d['ev'] else 2.
    s.v0,s.ev=v0,ev; s.vg=s.b*0; s.key=d['key']; s.f=d['grp']!='classical'; Q.append(s)
ker=np.exp(kap[:,None]*(np.zeros((1,NPH))))
def ring(s,m,Cv):
    """weight of every direction phi after folding the Gaussian of the measured v_tan with the speed prior"""
    mv=s.A@np.array(m)+s.b*s.v0+s.c; G=s.A@Cv@s.A.T+np.outer(s.b,s.b)*s.ev**2; Gi=np.linalg.inv(G); u_=np.array([np.cos(phi),np.sin(phi)])
    a=np.einsum('ip,ij,jp->p',u_,Gi,u_)+1/SIG**2; b=(mv@Gi)@u_   # integral over speed v dv exp(-a v^2/2 + b v)
    from scipy.special import erfcx
    x=-b/np.sqrt(2*a); k=mv@Gi@mv; g=np.exp(-k/2+0*x)   # common factor kept outside
    # I = 1/a + b/a*sqrt(pi/2a) * erfcx(x)   (exp(b^2/2a)*erfc(x) = erfcx(x) with x=-b/sqrt(2a))
    lx=np.where(x>-20,np.log(np.maximum(1/a+b/a*np.sqrt(np.pi/2/a)*erfcx(np.maximum(x,-20)),1e-300)),b*b/2/a+np.log(2*np.sqrt(np.pi/2/a)*np.maximum(b,1e-9)/a)); lx-=lx.max(); w=np.exp(lx); return w/w.sum()
for s in Q:
    c=s.s*np.cos(phi); s.kp=np.exp(np.outer(kap,c-1)); s.km=np.exp(np.outer(kap,-c-1)); s.den=np.exp(kap*(s.s-1))*i0e(kap*s.s); s.cos=c
Ak=2*kap/-np.expm1(-2*kap)
def grid(s,w):
    a,b=s.kp@w,s.km@w; F=ff[:,None,None]; return np.log((F*(Ak*a)[None,:,None]*cc+F*(Ak*b)[None,:,None]*(1-cc)+1-F)/(F*(Ak*s.den)[None,:,None]+1-F))
def L(x): m=x.max(); return m+np.log(np.exp(x-m).mean())
for s in Q:
    if s.key in m3: s.w3=ring(s,*m3[s.key]); s.g3=grid(s,s.w3)
    if s.key in m4: s.w4=ring(s,*m4[s.key]); s.g4=grid(s,s.w4)
H3=[s for s in Q if s.key in m3]; H4=[s for s in Q if s.key in m4]; W=sum(s.g3 for s in H3); W=W-W.max(); lw=W-np.log(np.exp(W).sum())
def LW(l,x): y=l+x; m=y.max(); return m+np.log(np.exp(y-m).sum())
fa=[s for s in H4 if s.f and s.key in m3]; print(MODE,opt,'n3',len(H3),'n4',len(H4),'faint both',len(fa))
for nm,T in(('classical DR3',[s.g3 for s in H3 if not s.f]),('classical DR4',[s.g4 for s in H4 if not s.f]),('faint DR3',[s.g3 for s in fa]),('faint DR4',[s.g4 for s in H4 if s.f]),('all DR4',[s.g4 for s in H4])):
    t=sum(T); p=np.exp(t-t.max()); c=np.cumsum(p.sum((1,2)))/p.sum(); print('  %-14s n=%2d ln B %.2f  f=%.2f (95%%: %.2f-%.2f)'%(nm,len(T),L(t),np.interp(.5,c,ff),np.interp(.025,c,ff),np.interp(.975,c,ff)))
wc=lambda w,s,lo: float(w[s.cos>=.8].sum()) if lo>0 else float(w[s.cos<=-.8].sum())
for nm,g in(('classical',False),('faint',True)): 
    z=[s for s in H4 if s.f==g]; z3=[s for s in H3 if s.f==g and s in H4]; print('   cones %s: DR3 +%.1f -%.1f  DR4 +%.1f -%.1f  chance %.1f each'%(nm,sum(wc(s.w3,s,1) for s in z3),sum(wc(s.w3,s,-1) for s in z3),sum(wc(s.w4,s,1) for s in z),sum(wc(s.w4,s,-1) for s in z),sum((s.cos>=.8).mean() for s in z)))
M=LW(lw,sum(s.g4-s.g3 for s in fa)); print('  M = %.2f'%M, 'largest single steps',sorted([(round(LW(lw,s.g4-s.g3),2),s.key) for s in fa],key=lambda q:-abs(q[0]))[:6])
if opt.get('loo'): print('  leave one out:',sorted([(round(LW(lw,sum(s.g4-s.g3 for s in fa if s is not o)),2),o.key) for o in fa])[:4],sorted([(round(LW(lw,sum(s.g4-s.g3 for s in fa if s is not o)),2),o.key) for o in fa])[-3:])
if NS:
    rng=np.random.default_rng(5); p=np.exp(lw).ravel(); p/=p.sum()
    for s in fa:   # draw true motions from N(m3,C3), prior weights added per model
        m,Cv=m3[s.key]; s.t=rng.multivariate_normal(m,Cv,4000); vv=s.t@s.A.T+s.b*s.v0+s.c; s.pw=np.exp(-(vv**2).sum(1)/2/SIG**2); s.cq=s.s*vv[:,0]/np.hypot(*vv.T)
        C4=np.array(m4[s.key][1]); C4=C4*min(1,.98*np.sqrt(np.linalg.eigvals(Cv@np.linalg.inv(C4)).real.min())**2); s.Ki=C4@np.linalg.inv(Cv); s.C4=C4; s.Lc=np.linalg.cholesky(C4-s.Ki@C4+1e-14*np.eye(2)); s.m3=np.array(m)
    R={}
    for mo in'AB':
        R[mo]=[]
        for _ in range(NS):
            if mo=='B': i,j,k=np.unravel_index(rng.choice(p.size,p=p),lw.shape); f,ka,c=ff[i],kap[j],cc[k]; A=f*Ak[j]
            T=0
            for s in fa:
                w=s.pw*(A*(c*np.exp(ka*(s.cq-1))+(1-c)*np.exp(-ka*(s.cq+1)))+1-f) if mo=='B' else s.pw
                cs=np.cumsum(w); t=s.t[np.searchsorted(cs,rng.random()*cs[-1])]; mm=t+s.Ki@(s.m3-t)+s.Lc@rng.standard_normal(2); T=T+grid(s,ring(s,mm,s.C4))-s.g3
            R[mo].append(LW(lw,T))
        R[mo]=np.array(R[mo])
    a,b=np.percentile(R['A'],95),np.percentile(R['B'],5); print('  chance: median %.2f (16-84 %.2f %.2f) share >= M %.3f; plane: median %.2f (%.2f %.2f) share <= M %.3f; limits %.2f %.2f -> %s; power TOWARDS %.2f AWAY %.2f'%(*np.percentile(R['A'],[50,16,84]),(R['A']>=M).mean(),*np.percentile(R['B'],[50,16,84]),(R['B']<=M).mean(),a,b,'TOWARDS' if M>a and M>=b else 'AWAY' if M<b and M<=a else 'UNDECIDED',((R['B']>a)&(R['B']>=b)).mean(),((R['A']<b)&(R['A']<=a)).mean()))
    np.savez(f"data/second_{opt.get('tag',MODE)}.npz",A=R['A'],B=R['B'],M=M)
