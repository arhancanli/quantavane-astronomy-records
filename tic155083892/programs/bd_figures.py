"""Figure 1 (dips) and figure 2 (orbit and mass).   python bd_figures.py   (needs matplotlib)"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from bdmodel import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; plt.rcParams.update({'font.family':'serif','font.size':9,'axes.linewidth':.7,'xtick.direction':'in','ytick.direction':'in'})
OUT=os.path.join(os.path.dirname(HERE),'figures'); os.makedirs(OUT,exist_ok=True); N=lambda r,a: float(r[a])
def best(m): return table('posterior_%s.csv'%m)[0]
def pars(r): e,w=N(r,'eccentricity'),np.radians(N(r,'omega_deg')); return dict(P=N(r,'period_d'),T0=N(r,'transit_time_btjd'),e=e,w=w),dict(aR=N(r,'a_over_rstar'),b=N(r,'impact'),k=N(r,'radius_ratio'),u1=N(r,'limb_u1'),u2=N(r,'limb_u2'))
q,o=pars(best('ecc')); HALF=.32; t,y,ex,n,s,info=windows(HALF); H=[];Y=[];S=[];OD=[]; m=dip(t,ex,**q,**o)
for j,sec,_ in info:
    i=n==j; h=t[i]-q['T0']-j*q['P']; A=np.vander(h/HALF,3); g=np.ones(len(h),bool)
    for _ in range(5): c=np.linalg.lstsq(A[g],y[i][g]+m[i][g],rcond=None)[0]; r=y[i]+m[i]-A@c; sg=1.4826*np.median(abs(r[g])); g=abs(r)<4*sg
    H.append(h[g]*24); Y.append((y[i]-A@c)[g]*1e3); S.append(np.full(g.sum(),sec)); OD.append(np.full(g.sum(),j%2))
H,Y,S,OD=map(np.concatenate,(H,Y,S,OD)); g=np.linspace(-5,5,600); M=lambda ex_,q_,o_: -dip(q_['T0']+g/24,np.full(600,ex_),**q_,**o_)*1e3
fig,ax=plt.subplots(1,2,figsize=(7.1,3.1),sharey=True,gridspec_kw=dict(width_ratios=[1.35,1],wspace=.05))
def bins(h,y_,w=.25): b=np.floor(h/w); u=np.unique(b[abs(h)<5]); return np.array([(h[b==z].mean(),y_[b==z].mean(),y_[b==z].std()/max(1,(b==z).sum()-1)**.5) for z in u if (b==z).sum()>3]).T
f=S!=2; a=ax[0]; a.plot(H,Y,'.',ms=2.2,c='.72',rasterized=True); x=bins(H[f],Y[f]); a.errorbar(x[0],x[1],x[2],fmt='o',ms=3,c='k',lw=.8,label='mean of 15 minutes'); a.plot(g,M(10/1440,q,o),c='#c0392b',lw=1.2,label='fit, $e$ free'); q2,o2=pars(best('circ')); a.plot(g,M(10/1440,q2,o2),c='#2471a3',lw=1,ls='--',label='fit, circular orbit'); a.set(xlim=(-5,5),ylim=(-8.5,3),xlabel='hours from the middle of the transit',ylabel='light, parts per thousand'); a.legend(frameon=False,fontsize=7.5,loc='lower left',handlelength=1.6); a.text(.97,.95,'all 14 dips',transform=a.transAxes,ha='right',va='top')
a=ax[1]
for d,c,l in((0,'#c0392b','even'),(1,'#2471a3','odd')): x=bins(H[f&(OD==d)],Y[f&(OD==d)],.4); a.errorbar(x[0]+.05*d,x[1],x[2],fmt='o' if d==0 else 's',ms=3,c=c,lw=.8,label=l+' orbits')
a.plot(g,M(10/1440,q,o),c='.4',lw=.8); a.set(xlim=(-5,5),xlabel='hours from the middle of the transit'); a.legend(frameon=False,fontsize=7.5,loc='lower left'); fig.savefig(OUT+'/transit.pdf',bbox_inches='tight',dpi=200); fig.savefig(OUT+'/transit.png',bbox_inches='tight',dpi=130); plt.close()
tv,v,ev,sn=velocities(); fig,ax=plt.subplots(1,2,figsize=(7.1,3.1),gridspec_kw=dict(width_ratios=[1.35,1],wspace=.22)); a=ax[0]; pp=np.linspace(-.05,1.05,400); D=table('posterior_ecc.csv'); C=[]
for r in D[1:601]: qq,_=pars(r); C.append(N(r,'gamma_km_s')+N(r,'K_km_s')*velocity(qq['T0']+pp*qq['P'],**qq))
a.fill_between(pp,*np.percentile(C,[15.87,84.13],0),color='#c0392b',alpha=.18,lw=0); r=best('ecc'); a.plot(pp,np.median(C,0),c='#c0392b',lw=1.2,label='$e$ free, with 68 percent range'); r=best('circ'); D2=table('posterior_circ.csv'); C2=[N(r,'gamma_km_s')+N(r,'K_km_s')*velocity(P0*pp+T00,P0,T00,0,0) for r in D2[1:601]]; a.plot(pp,np.median(C2,0),c='#2471a3',lw=1,ls='--',label='circular')
j=np.median([N(r,'extra_scatter_km_s') for r in D[1:]]); 
for d in(-1,0,1): z=((tv-T00)/P0)%1+d; k=(z>-.05)&(z<1.05); a.errorbar(z[k],v[k],np.hypot(ev[k],j),fmt='none',ecolor='.75',lw=.7); a.errorbar(z[k],v[k],ev[k],fmt='ko',ms=3,lw=.9)
a.axvline(0,c='.6',lw=.6,ls=':'); a.axvline(1,c='.6',lw=.6,ls=':'); a.set(xlim=(-.05,1.05),xlabel='orbit after a transit',ylabel='velocity of the star, km s$^{-1}$'); a.legend(frameon=False,fontsize=7.5,loc='upper left')
a=ax[1]; B=np.arange(20,121,2.5)
for m,c,l,ls in(('ecc','#c0392b','$e$ free','-'),('circ','#2471a3','circular','--'),('heavy','.35','heavier star','-.')): a.hist([N(r,'mass_mjup') for r in table('posterior_%s.csv'%m)[1:]],B,density=True,histtype='step',color=c,ls=ls,lw=1.2,label=l)
a.axvspan(75,80,color='.88',lw=0); a.text(82,a.get_ylim()[1]*.60,'stars',fontsize=8); a.text(72.5,a.get_ylim()[1]*1.0,'brown dwarfs',fontsize=8,ha='right') if False else None; a.set(xlim=(20,120),xlabel='mass of the companion, Jupiter masses',yticks=[],ylabel='probability'); a.legend(frameon=False,fontsize=7.5,loc='upper right'); fig.savefig(OUT+'/orbit.pdf',bbox_inches='tight',dpi=200); fig.savefig(OUT+'/orbit.png',bbox_inches='tight',dpi=130); print('RESULT figures')
