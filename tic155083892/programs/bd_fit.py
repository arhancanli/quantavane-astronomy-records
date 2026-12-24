"""Joint fit of the dips (TESS) and the single velocities (Gaia DR4).   python bd_fit.py ecc|circ|heavy|three [steps]
ecc = free eccentricity (main result), circ = circular orbit, heavy = as ecc but a star of 1.25 +- 0.10 solar masses,
three = as ecc but without sector 96, whose dips are shallower.
The note uses ecc from here; its two variants (circular, heavier star) come from bd_short.py, which needs seconds.
Output: tables/posterior_<mode>.csv (thinned draws) and a line in tables/posterior_summary.csv for every quantity."""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from bdmodel import *
mode=sys.argv[1] if len(sys.argv)>1 else 'ecc'; STEPS=int(sys.argv[2]) if len(sys.argv)>2 else 5000; rng=np.random.default_rng(155083892)
if mode=='heavy': MS,SMS=1.25,.10
HALF=.32; t,y,ex,n,s,info=windows(HALF); tv,v,ev,_=velocities()
if mode=='three': i=s!=96; t,y,ex,n,s=[a[i] for a in(t,y,ex,n,s)]
# ---- one parabola of baseline per dip, taken out by projection; noise per dip, raised for slow noise (1 hour means)
m0=dip(t,ex,P0,T00,0,0,11.6,.75,.0745,.25,.28); good=np.ones(len(t),bool); sig=np.zeros(len(t)); beta=[]
for j in np.unique(n):
    i=np.nonzero(n==j)[0]; A=np.c_[-m0[i],np.vander((t[i]-T00-j*P0)/HALF,3)]; g=np.ones(len(i),bool)
    for _ in range(6): c=np.linalg.lstsq(A[g],y[i][g],rcond=None)[0]; r=y[i]-A@c; sg=1.4826*np.median(abs(r[g])); g=abs(r)<4*sg
    q=np.floor((t[i][g]-t[i][0])*24).astype(int); w=[(r[g][q==a].mean(),(q==a).sum()) for a in np.unique(q) if (q==a).sum()>=(2 if s[i][0]==2 else 4)]; w=np.array(w); be=max(1.,np.sqrt(np.mean(w[:,0]**2*w[:,1]))/sg); beta.append(be); sig[i]=sg; good[i]=g
be=float(np.sqrt(np.mean(np.array(beta)**2))); sig*=be; t,y,ex,n,sig=[a[good] for a in(t,y,ex,n,sig)]; o=np.argsort(n,kind='stable'); t,y,ex,n,sig=[a[o] for a in(t,y,ex,n,sig)]
cut=np.r_[0,np.nonzero(np.diff(n))[0]+1,len(n)]; Qs=[np.linalg.qr(np.vander((t[a:b]-T00-n[a]*P0)/HALF,3))[0] for a,b in zip(cut[:-1],cut[1:])]
def lc_chi(m):
    c=0.
    for a,b,Q in zip(cut[:-1],cut[1:],Qs): r=y[a:b]+m[a:b]-1; r=r-Q@(Q.T@r); c+=(r*r).sum()/sig[a]**2
    return c
names=['P','T0','k','b','Ms','Rs','secosw','sesinw','K','gamma','lnjit','u1','u2']
def lnp(p):
    P,T0,k,b,M,R,ec,es,K,g,lj,u1,u2=p; e=ec*ec+es*es
    if not(0<=b<1+k and .02<k<.3 and e<.9 and .4<M<2.5 and .5<R<3 and 0<K<40 and -4<lj<3 and u1>0 and u2>-.2 and u1+u2<1): return -np.inf
    w=np.arctan2(es,ec) if e>0 else 0.; aR=a_over_r(P,M,R)
    if aR*(1-e)<1.5: return -np.inf
    l=-.5*((M-MS)/SMS)**2-.5*((R-RS)/SRS)**2-.5*((u1-.25)/.08)**2-.5*((u2-.28)/.08)**2+lj*.0
    s2=ev**2+np.exp(2*lj); l-=.5*((v-g-K*velocity(tv,P,T0,e,w))**2/s2+np.log(s2)).sum()
    return l-.5*lc_chi(dip(t,ex,P,T0,e,w,aR,b,k,u1,u2))
free=[i for i,x in enumerate(names) if not(mode=='circ' and x in('secosw','sesinw'))]; nd=len(free); base=np.array([P0,T00,.071,.6,MS,RS,.4,.4,6.5,-13.,.9,.25,.28]); 
if mode=='circ': base[6:8]=0
step=np.array([4e-6,8e-4,.001,.1,.05,.04,.1,.1,.7,.6,.15,.04,.04]); full=lambda q: np.r_[[q[free.index(i)] if i in free else base[i] for i in range(13)]]
W=52; X=[]
while len(X)<W:
    p=base+step*rng.standard_normal(13)*(np.arange(13)>=0); 
    if mode=='circ': p[6:8]=0
    if np.isfinite(lnp(p)): X.append(p[free])
X=np.array(X); L=np.array([lnp(full(x)) for x in X]); D=[]; LL=[]; acc=0; t0=time.time(); print('START',mode,STEPS,'steps, pid',os.getpid(),'dips',len(Qs),'points',len(t),'noise factor %.2f'%be,flush=True)
for it in range(STEPS):
    for h in(0,1):
        A=np.arange(h,W,2); B=np.arange(1-h,W,2); 
        if it%4==3:   # difference move, mixes along ridges
            i1,i2=rng.choice(B,len(A)),rng.choice(B,len(A)); Y=X[A]+(X[i1]-X[i2])*rng.choice([1.,2.38/np.sqrt(2*nd)],p=[.1,.9])+1e-7*step[free]*rng.standard_normal((len(A),nd)); lz=np.zeros(len(A))
        else: z=(1+rng.random(len(A)))**2/2; o_=X[rng.choice(B,len(A))]; Y=o_+z[:,None]*(X[A]-o_); lz=(nd-1)*np.log(z)
        for a,yy,q in zip(A,Y,lz):
            l=lnp(full(yy))
            if np.log(rng.random())<q+l-L[a]: X[a]=yy; L[a]=l; acc+=1
    if it>=STEPS//3 and it%10==0: D.append(X.copy()); LL.append(L.copy())
    if it%500==499: print(it+1,'%.0f s'%(time.time()-t0),'accepted %.2f'%(acc/(it+1)/W),'best %.1f'%L.max(),flush=True)
D=np.array(D); LL=np.array(LL); half=len(D)//2; F=np.zeros((D.shape[0]*W,13)); F[:]=base; F[:,free]=D.reshape(-1,nd); l=LL.ravel()
P,T0,k,b,M,Rr,ec,es,K,g,lj,u1,u2=F.T; e=ec**2+es**2; w=np.degrees(np.arctan2(es,ec)); aR=a_over_r(P,M,Rr); ci=b*(1+es*np.sqrt(e))/(aR*(1-e*e)); inc=np.degrees(np.arccos(ci)); m=mass(K,P,M,np.sin(np.radians(inc)),e); R2=k*Rr*RSUN_RJ; T14=P/np.pi*24*np.arcsin(np.clip(np.sqrt(np.maximum((1+k)**2-b*b,0))/aR/np.sqrt(1-ci**2),0,1))*np.sqrt(1-e*e)/(1+es*np.sqrt(e)); dens=m/R2**3*1.326; rho=M/Rr**3*1.41
O=dict(period_d=P,transit_time_btjd=T0,radius_ratio=k,impact=b,a_over_rstar=aR,inclination_deg=inc,duration_h=T14,star_mass_msun=M,star_radius_rsun=Rr,star_density_cgs=rho,K_km_s=K,gamma_km_s=g,extra_scatter_km_s=np.exp(lj),eccentricity=e,omega_deg=w,e_cos_omega=ec*np.sqrt(e),e_sin_omega=es*np.sqrt(e),mass_mjup=m,radius_rjup=R2,density_cgs=dens,a_au=aR*Rr*.00465047)
# drift between the two halves of the chain, in units of the posterior width
mm=m.reshape(len(D),W); print('drift of the mass between chain halves %.2f sigma; walkers scatter of means %.2f sigma'%((mm[:half].mean()-mm[half:].mean())/mm.std(),mm.mean(0).std()/mm.std()))
S=os.path.join(TAB,'posterior_summary.csv'); old=[r for r in (list(csv.DictReader(open(S))) if os.path.exists(S) else []) if r['fit']!=mode]
for a,x in O.items():
    q=np.percentile(x,[50,15.87,84.13,.135,99.865]); old.append(dict(fit=mode,quantity=a,median='%.8g'%q[0],minus='%.3g'%(q[0]-q[1]),plus='%.3g'%(q[2]-q[0]),low_3sigma='%.8g'%q[3],high_3sigma='%.8g'%q[4]))
for a,x in(('probability_mass_13_to_80',((m>13)&(m<80)).mean()),('probability_mass_above_80',(m>80).mean()),('probability_mass_above_75',(m>75).mean()),('probability_mass_below_13',(m<13).mean()),('best_log_likelihood',l.max()),('noise_factor',be),('draws',len(m))): old.append(dict(fit=mode,quantity=a,median='%.6g'%x,minus='',plus='',low_3sigma='',high_3sigma=''))
with open(S,'w') as f: q=csv.DictWriter(f,['fit','quantity','median','minus','plus','low_3sigma','high_3sigma']); q.writeheader(); q.writerows(old)
i=np.argsort(-l)[:1]; pick=np.r_[i,rng.choice(len(m),4000,replace=False)]
with open(os.path.join(TAB,'posterior_%s.csv'%mode),'w') as f:
    f.write('ln_likelihood,'+','.join(O)+',limb_u1,limb_u2\n')
    for j in pick: f.write('%.3f,'%l[j]+','.join('%.9g'%O[a][j] for a in O)+',%.4f,%.4f\n'%(u1[j],u2[j]))
for a in('mass_mjup','radius_rjup','K_km_s','eccentricity','omega_deg','impact','radius_ratio','duration_h','extra_scatter_km_s','period_d','transit_time_btjd'): q=np.percentile(O[a],[15.87,50,84.13]); print('%-20s %.7g  (%.7g to %.7g)'%(a,q[1],q[0],q[2]))
print('RESULT fit',mode,'draws',len(m),'mass %.1f'%np.median(m),'P(13-80) %.3f'%((m>13)&(m<80)).mean(),'%.0f s'%(time.time()-t0),flush=True)
