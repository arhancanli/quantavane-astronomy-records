import json,numpy as np,sys; from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=json.load(open('data/epoch_RvsEpochParametersSingle_421.json')); I=json.load(open('data/inner_421.json')); Pi,Ti=I['P'],I['T0']
t=np.array([r['obs_time_rv']+r['obs_time_bary_corr']/86400e9 for r in R])+2455197.5-2457000.; v=np.array([r['radial_velocity'] for r in R]); e=np.array([r['radial_velocity_error'] for r in R])
def kep(M,ec):
    E=M+ec*np.sin(M)
    for _ in range(60): E=E-(E-ec*np.sin(E)-M)/(1-ec*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+ec)*np.sin(E/2),np.sqrt(1-ec)*np.cos(E/2))
jit=3.
w=1/np.hypot(e,jit)
def lin(cols): A=np.array(cols).T; c,*_=np.linalg.lstsq(A*w[:,None],v*w,rcond=None); r=(v-A@c)*w; C=np.linalg.inv((A*w[:,None]).T@(A*w[:,None])); return c,np.sqrt(np.diag(C)),(r**2).sum()
one=np.ones(len(t)); f=2*np.pi*(t-Ti)/Pi
print('n',len(t),'span',t.min(),t.max(),'constant chi2',lin([one])[2])
c,ec,x=lin([one,np.sin(f),np.cos(f)]); print('inner only (free phase): gamma,sin,cos',c,ec,'chi2',x,' expected sin<0, cos=0 if the bright star is behind at eclipse')
# is the 2.3245 d signal found blind?
fr=np.linspace(1/60,.995,60000); X=np.array([lin([one,np.sin(2*np.pi*q*t),np.cos(2*np.pi*q*t)])[2] for q in fr]) if '-blind' in sys.argv else None
if X is not None: k=np.argsort(X)[:1]; print('blind best period',1/fr[k],X[k],'at P/2 etc')
# outer: circular scan with inner fixed phase
Ps=1/np.linspace(1/2500,1/4,40000); X2=np.array([lin([one,np.sin(f),np.sin(2*np.pi*t/p),np.cos(2*np.pi*t/p)])[2] for p in Ps]); k=np.argsort(X2); top=[]
for j in k:
    if all(abs(1/Ps[j]-1/q)>1/1500 for q,_ in top): top.append((Ps[j],X2[j]))
    if len(top)>5: break
print('outer scan, chi2 inner only fixed phase',lin([one,np.sin(f)])[2],'best outer periods',[(round(a,3),round(b,1)) for a,b in top])
def model(q,t=t): 
    g,K1,P,K,h,kk,Tc=q; ec=min(np.hypot(h,kk)**2,.95); om=np.arctan2(kk,h) # h=sqrt e cos w
    nu0=np.pi/2-om; E0=2*np.arctan(np.sqrt((1-ec)/(1+ec))*np.tan(nu0/2)); M0=E0-ec*np.sin(E0); nu=kep(2*np.pi*(t-Tc)/P+M0,ec)
    return g-K1*np.sin(2*np.pi*(t-Ti)/Pi)+K*(np.cos(nu+om)+ec*np.cos(om))
# Tc = time when bright star is at maximum distance (third star in front of it)
best=None
for P0 in (77.69,77.62):
  for Tc in np.arange(900,978,6):
    for h,kk in ((.1,.1),(-.4,-.1),(.3,-.3)):
        r=least_squares(lambda q:(v-model(q))*w,[0,40,P0,18,h,kk,Tc],x_scale=[5,5,.1,5,.2,.2,3],bounds=([-60,0,76,0,-.9,-.9,860],[60,90,79.5,80,.9,.9,1020]))
        if best is None or r.cost<best.cost-1e-6: best=r
q=best.x; C=np.linalg.inv(best.jac.T@best.jac); s=np.sqrt(np.diag(C)); ecc=np.hypot(q[4],q[5])**2
print('FULL chi2 %.1f dof %d'%(2*best.cost,len(t)-7)); 
for n,a,b in zip(('gamma','K1 inner','P outer','K outer','sqrt(e)cos w','sqrt(e)sin w','T(third star in front)'),q,s): print('  %-24s %10.4f +- %.4f'%(n,a,b))
print('  e %.3f omega %.0f'%(ecc,np.degrees(np.arctan2(q[5],q[4]))))
def other(q):
    ec=np.hypot(q[4],q[5])**2; om=np.arctan2(q[5],q[4]); f=lambda nu:(lambda E:E-ec*np.sin(E))(2*np.arctan(np.sqrt((1-ec)/(1+ec))*np.tan(nu/2)))
    return q[6]+((f(-np.pi/2-om)-f(np.pi/2-om))/(2*np.pi)%1)*q[2]
rng=np.random.default_rng(1); S=rng.multivariate_normal(q,C,4000); S=S[(np.hypot(S[:,4],S[:,5])<.95)]
print('third star BEHIND at',other(q),'+-',np.std([((other(x)-other(q)+38)%77.6)-38 for x in S]))
for d in (3094.65,4103.66):
    n=np.round((d-S[:,6])/S[:,2]); z=(d-S[:,6])-n*S[:,2]; n0=round((d-q[6])/q[2]); print(d,'front conj cycles',n0,'O-C %.2f d'%(d-q[6]-n0*q[2]),'+- %.2f'%np.std(S[:,6]+n0*S[:,2]))
    m0=round((d-other(q))/q[2]); print('   behind conj O-C %.2f'%(d-other(q)-m0*q[2]))
json.dump(dict(q=list(q),C=C.tolist()),open('data/rvfit_421.json','w'))
# with the period forced to 1009.01/n
print('chi2 when outer period is forced (each with all else free):')
for n in range(10,17):
    p=1009.01/n; b=min((least_squares(lambda y:(v-model(np.r_[y[:2],p,y[2:]]))*w,[0,40,18,h,kk,Tc],x_scale=[5,5,5,.2,.2,3],bounds=([-60,0,0,-.9,-.9,860],[60,90,80,.9,.9,1020])) for Tc in np.arange(900,978,9) for h,kk in ((.1,.1),(-.4,-.1))),key=lambda r:r.cost); print('  n=%d P=%.3f chi2 %.1f K %.1f Tc %.2f'%(n,p,2*b.cost,b.x[2],b.x[5]))
fig,a=plt.subplots(1,2,figsize=(14,5)); qi=q.copy(); qi[1]=0; qo=q.copy(); qo[3]=0
p=((t-Ti)/Pi)%1; a[0].errorbar(p,v-model(qi),1/w,fmt='k.'); z=np.linspace(0,1,300); a[0].plot(z,-q[1]*np.sin(2*np.pi*z),'r'); a[0].set_title('Gaia epoch RV minus outer orbit, phase of the TESS eclipses (P=%.5f)'%Pi)
p=((t-q[6])/q[2])%1; a[1].errorbar(p,v-model(qo)+0,1/w,fmt='k.'); zt=q[6]+z*q[2]; a[1].plot(z,model(qi*np.r_[1,1,1,1,1,1,1],zt)-q[0],'r'); a[1].set_title('RV minus inner orbit, outer P=%.2f'%q[2]); plt.savefig('plots/rv_421.png',dpi=65)
