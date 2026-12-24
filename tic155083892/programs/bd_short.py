"""Short second calculation for two variants of the main fit (seconds, not minutes).   python bd_short.py
circ  = circular orbit: velocities solved exactly for K, mean and extra scatter; shape of the dip on a grid of a/R, b, k; star from the same tables.
heavy = star of 1.25 +- 0.10 solar masses: the draws of the main fit (posterior_ecc.csv) weighted anew.
Adds both to tables/posterior_summary.csv and writes tables/posterior_circ.csv, posterior_heavy.csv."""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from bdmodel import *
rng=np.random.default_rng(24); t0=time.time(); HALF=.32; S=os.path.join(TAB,'posterior_summary.csv'); keep=[r for r in csv.DictReader(open(S)) if r['fit']=='ecc']
d=table('dips.csv'); n_=np.array([float(r['orbit']) for r in d]); y_=np.array([float(r['mid_time_btjd']) for r in d]); w=1/(np.array([float(r['error_d']) for r in d])**2+.0008**2); A=np.c_[np.ones(len(d)),n_]; V=np.linalg.inv((A*w[:,None]).T@A); x=V@(A*w[:,None]).T@y_; T0,P=x
# ---- dips, one parabola each, noise as in bd_fit.py
t,y,ex,n,s,info=windows(HALF); m0=dip(t,ex,P,T0,0,0,11.6,.75,.0745,.25,.28); G=[]
for j in np.unique(n):
    i=np.nonzero(n==j)[0]; B=np.vander((t[i]-T0-j*P)/HALF,3); g=np.ones(len(i),bool)
    for _ in range(6): c=np.linalg.lstsq(np.c_[-m0[i],B][g],y[i][g],rcond=None)[0]; r=y[i]-np.c_[-m0[i],B]@c; sg=1.4826*np.median(abs(r[g])); g=abs(r)<4*sg
    G.append((i[g],np.linalg.qr(B[g])[0],sg*1.12))
def chi(P_,T_,e,w_,aR,b,k,u1=.25,u2=.28):
    m=dip(t,ex,P_,T_,e,w_,aR,b,k,u1,u2); c=0
    for i,Q,sg in G: r=y[i]+m[i]-1; r=r-Q@(Q.T@r); c+=(r*r).sum()/sg**2
    return c
# ---- velocities, circular: extra scatter on a grid, K and mean exactly
tv,v,ev,_=velocities(); X=np.c_[np.ones(len(v)),-np.sin(2*np.pi*(tv-T0)/P)]; g=np.linspace(-3,2.5,300); H=[]
for l in g: W=1/(ev**2+np.exp(2*l)); C=np.linalg.inv((X*W[:,None]).T@X); q=C@((X*W[:,None]).T@v); H.append((q,C,-.5*((v-X@q)**2*W).sum()+.5*np.log(W).sum()+.5*np.linalg.slogdet(C)[1]))
L=np.array([h[2] for h in H]); pj=np.exp(L-L.max()); pj/=pj.sum(); N=4000; J=rng.choice(len(g),N,p=pj); D=np.array([rng.multivariate_normal(H[j][0],H[j][1]) for j in J])
# ---- shape: for every a/R and b the best k and its error from a parabola
AR=np.arange(8.5,15.01,.5); BB=np.arange(0,.93,.04); ks=np.array([.068,.073,.078]); Z=[]
for a in AR:
    for b in BB:
        c=np.array([chi(P,T0,0,0,a,b,k) for k in ks]); u=np.polyfit(ks,c,2)
        if u[0]<=0: continue
        k=-u[1]/2/u[0]; Z.append((a,b,k,u[0]**-.5,np.polyval(u,k)))
Z=np.array(Z); c0=Z[:,4].min(); M=rng.normal(MS,SMS,60000); R=rng.normal(RS,SRS,60000); ar=a_over_r(P,M,R); La=np.array([(np.exp(-.5*(Z[Z[:,0]==a][:,4]-c0))*Z[Z[:,0]==a][:,3]).sum() for a in AR]); pr=np.exp(np.interp(ar,AR,np.log(La+1e-300),left=-700,right=-700)); pick=rng.choice(60000,N,p=pr/pr.sum()); M,R,ar=M[pick],R[pick],ar[pick]; b=np.empty(N); k=np.empty(N)
for i in range(N): z=Z[Z[:,0]==AR[np.argmin(abs(AR-ar[i]))]]; p=np.exp(-.5*(z[:,4]-z[:,4].min()))*z[:,3]; q=z[rng.choice(len(z),p=p/p.sum())]; b[i]=max(0,q[1]+rng.uniform(-.02,.02)); k[i]=rng.normal(q[2],q[3])
PT=rng.multivariate_normal(x,V,N); inc=np.degrees(np.arccos(b/ar)); K=D[:,1]; m=mass(K,PT[:,1],M,np.sin(np.radians(inc)),0); R2=k*R*RSUN_RJ
O=dict(period_d=PT[:,1],transit_time_btjd=PT[:,0],radius_ratio=k,impact=b,a_over_rstar=ar,inclination_deg=inc,duration_h=P/np.pi*24*np.arcsin(np.sqrt((1+k)**2-b*b)/ar/np.sin(np.radians(inc))),star_mass_msun=M,star_radius_rsun=R,star_density_cgs=M/R**3*1.41,K_km_s=K,gamma_km_s=D[:,0],extra_scatter_km_s=np.exp(g[J]),eccentricity=0*M,omega_deg=0*M,e_cos_omega=0*M,e_sin_omega=0*M,mass_mjup=m,radius_rjup=R2,density_cgs=m/R2**3*1.326,a_au=ar*R*.00465047)
# ---- how much better is the stretched orbit? the same misfit function for both best cases
def lrv(K_,g_,j_,P_,T_,e,w_): s2=ev**2+j_**2; return -.5*((v-g_-K_*velocity(tv,P_,T_,e,w_))**2/s2+np.log(s2)).sum()
def star(M_,R_): return -.5*((M_-MS)/SMS)**2-.5*((R_-RS)/SRS)**2
def parts(r):
    f=lambda a: float(r[a]); o=(f('period_d'),f('transit_time_btjd'),f('eccentricity'),np.radians(f('omega_deg')))
    return lrv(f('K_km_s'),f('gamma_km_s'),f('extra_scatter_km_s'),*o),-.5*chi(*o,f('a_over_rstar'),f('impact'),f('radius_ratio'),f('limb_u1'),f('limb_u2')),star(f('star_mass_msun'),f('star_radius_rsun'))
be=max((parts(r) for r in table('posterior_ecc.csv')[:150]),key=sum)
q=H[L.argmax()][0]; a=[(lrv(q[1],q[0],np.exp(l),P,T0,0,0)) for l in g]; bc=max(((max(a),-.5*z[4],-.5*((z[0]-a_over_r(P,MS,RS))/(a_over_r(P,MS,RS)*np.hypot(SMS/MS/3,SRS/RS)))**2) for z in Z),key=sum); gain=sum(be)-sum(bc); print('best stretched orbit: velocities %.1f dips %.1f star %.1f | best circle: %.1f %.1f %.1f | gain %.1f'%(*be,*bc,gain))
def add(fit,O):
    for a_,z in O.items(): q=np.percentile(z,[50,15.87,84.13,.135,99.865]); keep.append(dict(fit=fit,quantity=a_,median='%.8g'%q[0],minus='%.3g'%(q[0]-q[1]),plus='%.3g'%(q[2]-q[0]),low_3sigma='%.8g'%q[3],high_3sigma='%.8g'%q[4]))
    z=O['mass_mjup']
    for a_,u in(('probability_mass_13_to_80',((z>13)&(z<80)).mean()),('probability_mass_above_80',(z>80).mean()),('probability_mass_above_75',(z>75).mean()),('probability_mass_below_13',(z<13).mean()),('draws',len(z))): keep.append(dict(fit=fit,quantity=a_,median='%.6g'%u,minus='',plus='',low_3sigma='',high_3sigma=''))
    q=np.percentile(z,[15.87,50,84.13]); r=np.percentile(O['radius_rjup'],[15.87,50,84.13]); print(fit,'mass %.1f (%.1f to %.1f) radius %.3f (%.3f to %.3f)'%(q[1],q[0],q[2],r[1],r[0],r[2]))
def out(fit,O,first):
    with open(os.path.join(TAB,'posterior_%s.csv'%fit),'w') as h:
        h.write('ln_likelihood,'+','.join(O)+',limb_u1,limb_u2\n'); [h.write('%s,'%(l if l is not None else '')+','.join('%.9g'%z for z in r)+',0.25,0.28\n') for l,r in first]
add('circ',O); z=Z[Z[:,4].argmin()]; bb=[P,T0,z[2],z[1],z[0]]+[np.median(O[a_]) for a_ in list(O)[5:]]; out('circ',O,[(None,bb)]+[(None,[O[a_][i] for a_ in O]) for i in range(N)])
E=table('posterior_ecc.csv')[1:]; Q={a_:np.array([float(r[a_]) for r in E]) for a_ in O}; w=np.exp(-.5*((Q['star_mass_msun']-1.25)/.10)**2+.5*((Q['star_mass_msun']-MS)/SMS)**2); w/=w.sum(); print('heavier star: effective number of draws %.0f'%(1/(w*w).sum())); i=rng.choice(len(w),N,p=w); Q={a_:z[i] for a_,z in Q.items()}; add('heavy',Q); out('heavy',Q,[(None,[Q[a_][0] for a_ in Q])]+[(None,[Q[a_][i] for a_ in Q]) for i in range(N)])
keep.append(dict(fit='circ',quantity='ln_likelihood_below_free_fit',median='%.2f'%gain,minus='',plus='',low_3sigma='',high_3sigma=''))
with open(S,'w') as h: q=csv.DictWriter(h,['fit','quantity','median','minus','plus','low_3sigma','high_3sigma']); q.writeheader(); q.writerows(keep)
print('RESULT short %.0f s'%(time.time()-t0))
