import sys; sys.path.insert(0,'.')
from wd2_raw import *; import pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from wd2_scan_lib import path,tt
P=pd.read_csv('data/part1_raw.csv').set_index('name'); N=[('Stein 2051 B',470826482637310848,'orb'),('van Maanen 2',2552928187080872832,'mul'),('EGGR 199',1711005951573009792,'orb'),('LP 783-3',5717278911884258176,'orb_supp'),('G 99-47',3320184202856435840,'acc')]; NM={'LP 783-3':'LP 783-3 (GJ 283 A)'}
plt.rcParams.update({'font.family':'serif','font.size':8.5}); fig,ax=plt.subplots(2,5,figsize=(10.6,4.7),gridspec_kw=dict(hspace=.42,wspace=.33)); K=2*YR/AU*M; store=[]
for j,(n,s,tb) in enumerate(N):
    d=load(s); r=pd.read_csv('data/dr4_%s.csv'%tb,low_memory=False); r=r[r.source_id==s].iloc[0]; t,p,f,w,e,_=d; c=np.zeros(len(t))
    if tb!='acc': X=kep(t,r.period/365.25,r.eccentricity,r.t_periastron/365.25,np.radians(r.arg_periastron),np.radians(r.pos_ascending_node),np.radians(r.inclination),r.semi_major_axis); c+=X[0]*np.sin(p)+X[1]*np.cos(p)
    if tb in('acc','mul'): c+=(r.acceleration_ra*t*t/2+r.derivative_acceleration_ra*t**3/6)*np.sin(p)+(r.acceleration_dec*t*t/2+r.derivative_acceleration_dec*t**3/6)*np.cos(p)
    S=max(1,fitlin(d,0.,c,free=True)[3]); V=np.arange(-1100,1101,25.); out=[]
    for cc in (c,None):
        L_=[]
        for v in V:
            x,_c,_l,_s=fitlin(d,v,cc,it=15); q=1/(1+RHO(v,x[2])*t); m=x[0]*np.sin(p)+x[1]*np.cos(p)+x[2]*q*f+t*q*(x[3]*np.sin(p)+x[4]*np.cos(p)); z=(w-(0 if cc is None else cc)-m)/e; L_.append(float((9*S*S*np.log1p((z/(3*S))**2)).sum()/S/S))
        out.append(np.array(L_))
    b=min(o.min() for o in out); a=ax[0,j]; a.plot(V,out[0]-b+1,color='#b03030',lw=1.5); a.plot(V,out[1]-b+1,color='#2050a0',lw=1.5); a.axvline(P.v_used[n],color='#b03030',ls=':',lw=1); a.axvline(P.v_free[n],color='#2050a0',ls=':',lw=1); a.set_yscale('log'); a.set_title(NM.get(n,n),fontsize=9); a.set_xlabel('assumed velocity (km/s)'); a.set_xticks([-1000,0,1000]); [store.append((n,v,x_,y_)) for v,x_,y_ in zip(V,out[0]-b,out[1]-b)]
    if j==0: a.set_ylabel(r'misfit, $\Delta\chi^2+1$')
    mu=np.hypot(r.pmra,r.pmdec); ux,uy=r.pmra/mu,r.pmdec/mu; g=np.zeros((2,len(tt)))
    if tb!='acc':
        q=path(r); g+=np.array(q)
    if tb in('acc','mul'): g+=np.array([r.acceleration_ra*tt**2/2+r.derivative_acceleration_ra*tt**3/6,r.acceleration_dec*tt**2/2+r.derivative_acceleration_dec*tt**3/6])
    B_=np.linalg.qr(np.array([np.ones_like(tt),tt]).T)[0]; al=g[0]*ux+g[1]*uy; al=al-B_@(B_.T@al); pr=K*r.parallax*mu*(P.v_used[n]-P.v_free[n])*tt**2/2; pr=pr-B_@(B_.T@pr); a=ax[1,j]
    if tb=='mul': a.plot(tt+2017.5,al,color='#b03030',lw=.5,alpha=.7)
    else: a.plot(tt+2017.5,al,color='#b03030',lw=1.6)
    a.plot(tt+2017.5,pr,color='k',ls='--',lw=1.1); a.set_xlabel('year'); a.set_xticks([2015,2017,2019])
    if j==0: a.set_ylabel('bend along the proper motion (mas)')
fig.savefig('release/fig1.pdf',bbox_inches='tight'); fig.savefig('out/fig1.png',dpi=110,bbox_inches='tight'); pd.DataFrame(store,columns=['star','velocity_kms','dchi2_published_solution_kept','dchi2_no_companion']).round(2).to_csv('release/velocity_profiles.csv',index=False); print('fig1 done')
