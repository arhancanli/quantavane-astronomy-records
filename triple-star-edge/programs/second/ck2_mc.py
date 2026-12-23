"""sampling of the two-orbit solution from raw positions; tilt; forced forward inner orbit; velocities"""
import sys; sys.path.insert(0,sys.argv[1]); from ck2_lib import *; from ck2_orb import *
i=sys.argv[2]; N=int(sys.argv[3]); d=np.load(D+'ep/%s.npz'%i); t,w,s,psi,pf=transits(d['e']); z=Star(t,w,s,psi,pf); T=sample(); j=list(T['id']).index(i)
p=np.array([1/T['Po'][j],T['eo'][j],2*np.pi*T['To'][j]/T['Po'][j],1/T['Pi'][j],T['ei'][j],2*np.pi*T['Ti'][j]/T['Pi'][j]]); z.setj(.05); p,c=z.refine(p); z.fitjit(p); p,c=z.refine(p); p=p.copy(); chi=c; z.setj(max(z.jit,.003)); red=c/(z.n-17); print('chi2 %.1f n %d jit %.3f'%(c,z.n,z.jit))
infl=max(1,red)**.5
def lp(p):
    if not(0<=p[1]<.98 and 0<=p[4]<.98 and p[0]>0 and p[3]>0): return -1e99,None,None
    A=z.B(p)/z.s[:,None]/infl; b=z.w/z.s/infl; Q,R=np.linalg.qr(A); y=Q.T@b; return -.5*((b@b)-(y@y))-np.log(abs(np.diag(R))).sum(),R,y
rng=np.random.default_rng(1); st=np.array([2e-7*4,.004,.02,5e-6,.05,.15]); 
# proposal from a numerical Hessian-like pilot
cur=lp(p)[0]; q=p.copy(); C=np.diag(st**2); X=[]; acc=0; sc=.5; out=[]
for k in range(N):
    if k in(1500,3000,5000): C=np.cov(np.array(X[-1200:]).T)+1e-16*np.eye(6); sc=1.
    r=q+sc*rng.multivariate_normal(np.zeros(6),C*2.4**2/6); l,R,y=lp(r)
    if np.log(rng.random())<l-cur: q,cur=r,l; acc+=1; keep=(R,y)
    X.append(q.copy())
    if k>6000 and k%5==0 and acc:
        l,R,y=lp(q); x=np.linalg.solve(R,y+rng.standard_normal(len(y))); a,b=cam(*x[5:9]),cam(*x[9:13]); out.append((1/q[0],q[1])+a+(1/q[3],q[4])+b+(x[2],q[2],q[5]))
O=np.array(out,float); print('acc %.2f'%(acc/N),'draws',len(O)); nm='Po eo ao io Oo wo Pi ei ai ii Oi wi plx mo mi'.split()
for k,n in enumerate(nm): print(n,'%.4f +- %.4f'%(np.median(O[:,k]),O[:,k].std()),end='; ')
R=np.radians; J=lambda g: np.degrees(np.arccos(np.clip(np.cos(R(O[:,3]))*np.cos(R(O[:,9]))+g*np.sin(R(O[:,3]))*np.sin(R(O[:,9]))*np.cos(R(O[:,4]-O[:,10])),-1,1)))
for g in(1,-1): print('\ntilt node',g,'median %.1f'%np.median(J(g)),'5-95%%: %.1f %.1f'%tuple(np.percentile(J(g),[5,95])),'share below 90: %.4f'%np.mean(J(g)<90),end='')
print('\ninner inclination: max of draws %.1f, 99.9%% %.1f'%(O[:,9].max(),np.percentile(O[:,9],99.9))); np.save(D+'mc_%s.npy'%i,O)
if len(sys.argv)>4: sys.exit()
# forced: inner orbit seen edge-on or turning the other way: AG-BF<=0 for the inner orbit
from scipy.optimize import minimize
def forced(m):  # inner Thiele-Innes from a,i,O,w with i>=90
    E=orb(z.t,z.psi,*m[6:9]); a,ci,O_,w_=m[2],-abs(np.sin(m[3])),m[4],m[5]; cO,sO,cw,sw=np.cos(O_),np.sin(O_),np.cos(w_),np.sin(w_)
    TI=a*np.array([cw*cO-sw*sO*ci,cw*sO+sw*cO*ci,-sw*cO-cw*sO*ci,-sw*sO+cw*cO*ci]); return E@TI
def g(m):
    if not(0<=m[7]<.97 and 0<=m[1]<.97): return 1e6
    B=np.hstack([base(z.t,z.psi,z.pf),orb(z.t,z.psi,1/m[0]/1000,m[1],m[9])]); r=(z.w-forced(m))/z.s; A=B/z.s[:,None]; x=np.linalg.lstsq(A,r,rcond=None)[0]; return ((r-A@x)**2).sum()
b=1e9
for a0 in(.15,.25):
  for ci0 in(0.05,.6):
    for O0 in(np.radians(101),np.radians(11)):
      for w0 in(0,1.6,3.1,4.7):
        r=minimize(g,[1/p[0]/1000,p[1],a0,ci0,O0,w0,p[3],p[4],p[5],p[2]],method='Nelder-Mead',options=dict(maxfev=1500,initial_simplex=None,xatol=1e-7,fatol=.01)); 
        if r.fun<b: b=r.fun; mb=r.x
r=minimize(g,mb,method='Nelder-Mead',options=dict(maxfev=6000,xatol=1e-8,fatol=1e-3)); print('best with the inner orbit turning the other way: chi2 %.1f against %.1f; i_in %.1f, P_in %.1f'%(r.fun,chi,np.degrees(np.arccos(-abs(np.sin(r.x[3])))),1/r.x[6]))
v=d['rv']; 
if len(v):
    v=v[(v[:,3]>0)&np.isfinite(v[:,1])]; tv=v[:,0]-2739.375
    def tmpl(P,e,a,inc,w,m0,plx):
        E=kep(2*np.pi*tv/P-m0,e); nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); K=29.7847*a/plx*np.sin(R(inc))/(P/365.25)/np.sqrt(1-e*e); return K*(np.cos(nu+R(w))+e*np.cos(R(w))),K
    res=[]
    for o in O[::max(1,len(O)//300)]:
        a,Ka=tmpl(o[0],o[1],o[2],o[3],o[5],o[13],o[12]); b_,Kb=tmpl(o[6],o[7],o[8],o[9],o[11],o[14],o[12]); A=np.array([np.ones(len(tv)),a,b_]).T; W=1/np.sqrt(v[:,2]**2+1.5**2); y=v[:,1]
        for _ in range(8): x=np.linalg.lstsq(A*W[:,None],y*W,rcond=None)[0]; rr=(y-A@x)*W; WW=W*np.where(abs(rr)>2.5,np.sqrt(2.5/np.maximum(abs(rr),1e-9)),1); x=np.linalg.lstsq(A*WW[:,None],y*WW,rcond=None)[0]
        cv=np.linalg.inv((A*W[:,None]).T@(A*W[:,None])); c0=((y-np.average(y,weights=W**2))*W)@((y-np.average(y,weights=W**2))*W); res.append((x[0],x[1],x[2],cv[1,1]**.5,cv[2,2]**.5,Ka,Kb,(rr**2).sum(),c0))
    q=np.median(res,0); print('velocities n %d: outer factor %.2f+-%.2f, inner factor %.2f+-%.2f (1 or -1 expected; same sign: node difference as listed, opposite: +180); K predicted %.2f %.2f km/s; chi2 %.1f, constant %.1f'%(len(v),q[1],q[3],q[2],q[4],q[5],q[6],q[7],q[8]))
