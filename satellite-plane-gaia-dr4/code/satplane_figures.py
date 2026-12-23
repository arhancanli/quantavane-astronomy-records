"""figures of the paper from the tables and results of the three programs"""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/satplane_figures.py
from satplane_model import *
import csv,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['STIX Two Text','STIXGeneral','Times New Roman'],'mathtext.fontset':'stix','font.size':9,'axes.linewidth':.6,'xtick.direction':'in','ytick.direction':'in'})
RED,BLU,GRY,ORA='#b03a2e','#1f618d','#7f8c8d','#d68910'; which=sys.argv[1:] or ['1','2','3','4']
T=list(csv.DictReader(open('data/table_satellites.csv'))); N=json.load(open('data/new_galaxies.json')); F_=lambda r,k: float(r[k])
if '1' in which:
    rng=np.random.default_rng(3); fig=plt.figure(figsize=(7.3,3.15)); ax=fig.add_axes([.035,.09,.60,.90],projection='aitoff'); az=fig.add_axes([.675,.12,.32,.78]); wr=lambda l: np.radians((np.asarray(l,float)-180+180)%360-180)
    north=np.array([0,0,1.])-n0[2]*n0; north/=np.linalg.norm(north); east=np.cross(north,n0); east=east if east@unit(NPL[0]+20,0)>0 else -east
    def zoom(P): P=np.atleast_2d(P); th=np.degrees(np.arccos(np.clip(P@n0,-1,1))); x,y=P@east,P@north; h=np.hypot(x,y)+1e-12; return th*x/h,th*y/h
    for s in(1,-1):
        n=n0*s; a=np.cross(n,[0,0,1]);a/=np.linalg.norm(a);b=np.cross(n,a); ph=np.linspace(0,2*np.pi,400); c=np.cos(np.radians(36.87))*n[:,None]+np.sin(np.radians(36.87))*(np.outer(a,np.cos(ph))+np.outer(b,np.sin(ph))); l,bb=lb(c.T); ax.plot(wr(l),np.radians(bb),'k.',ms=1.1 if s>0 else .5)
    ph=np.linspace(0,2*np.pi,300); az.plot(36.87*np.cos(ph),36.87*np.sin(ph),'k-',lw=1); az.plot(0,0,'k+',ms=6)
    lab=dict(bootes_5=(6,0,'left'),leo_4=(-6,2,'right'),pegasus_4=(-6,-6,'right'),lmc=(-4,-9,'right'),draco_1=(-6,-3,'right'),ursa_minor_1=(4,-9,'left'),carina_1=(-6,-6,'right'),fornax_1=(5,-3,'left'),leo_2=(-6,-7,'right'),canes_venatici_1=(7,-8,'left'),crater_2=(-3,6,'right'),grus_2=(5,-9,'left'),tucana_4=(6,-10,'right'),leo_6=(4,-9,'center'),canes_venatici_2=(5,4,'left'))
    for r in T:
        k=r['galaxy']; g=r['group']; new=r['new_after_rule']=='1'; cloud=g=='cloud' or k=='delve_2'; col=RED if g=='classical' else GRY if cloud else ORA if new else BLU
        m=(F_(r,'pmra_dr4'),F_(r,'pmdec_dr4')); C=cov(F_(r,'e_pmra_dr4'),F_(r,'e_pmdec_dr4'),F_(r,'corr_dr4')); n=250; p=rng.multivariate_normal(m,C,n); D=np.maximum(rng.normal(F_(r,'distance_kpc'),F_(r,'e_distance'),n),1); v=rng.normal(F_(r,'vlos'),F_(r,'e_vlos'),n); X,V=gal(F_(r,'ra'),F_(r,'dec'),D,p[:,0],p[:,1],v); Q=poles(X,V); l,b=lb(Q); q0=unit(F_(r,'l_pole'),F_(r,'b_pole')); mk={'classical':'s'}.get(g,'^' if new else 'o')
        ax.plot(wr(l),np.radians(b),'.',ms=1.3,color=col,alpha=.28,mew=0,zorder=1); ax.plot(wr(F_(r,'l_pole')),np.radians(F_(r,'b_pole')),mk,ms=4.6 if g=='classical' else 3.9,color=col,mec='k',mew=.4,zorder=3)
        x,y=zoom(Q); o=np.hypot(x,y)<50; az.plot(x[o],y[o],'.',ms=1.6,color=col,alpha=.35,mew=0,zorder=1); x,y=zoom(q0)
        if np.hypot(x,y)[0]<46:
            az.plot(x,y,mk,ms=5.2,color=col,mec='k',mew=.4,zorder=3)
            if k in lab: az.annotate({'lmc':'Large Cloud'}.get(k,r['name']),(x[0],y[0]),fontsize=6.2,xytext=lab[k][:2],ha=lab[k][2],textcoords='offset points',zorder=4,color=col)
    az.set_xlim(-46,46); az.set_ylim(-46,46); az.set_aspect('equal'); az.set_xlabel('degrees from the normal',fontsize=7); az.tick_params(labelsize=6); az.set_title('inside the cone of 36.87°',fontsize=7.5,pad=3)
    ax.set_xticks(np.radians(np.arange(-150,180,30))); ax.set_xticklabels([f'{(180+x)%360}°' for x in range(-150,180,30)],fontsize=5.5); ax.set_yticks(np.radians(np.arange(-60,61,15))); ax.tick_params(axis='y',labelsize=5.5); ax.grid(alpha=.3,lw=.4)
    for c,m,t in((RED,'s','classical (10)'),(BLU,'o','faint, main sample (35)'),(GRY,'o','family of the Large Cloud (7)'),(ORA,'^','announced later (3)')): ax.plot([],[],m,color=c,mec='k',mew=.4,ms=4.5,label=t)
    ax.legend(loc='upper left',fontsize=6,frameon=False,bbox_to_anchor=(-.03,-.0),ncol=4,columnspacing=1,handletextpad=.2); fig.savefig('figures/fig1.pdf'); fig.savefig('figures/fig1.png',dpi=150)
if '2' in which:
    sys.argv=['x','P','0','lmcfam=1','new=1']; import io,contextlib
    G={'__file__':os.path.abspath('code/satplane_second.py')}
    with contextlib.redirect_stdout(io.StringIO()): exec(open('code/satplane_second.py').read(),G)
    J=json.load(open('data/lists_program2.json')); X={s.key:s for s in G['H4']}; fam=[r['galaxy'] for r in T if r['group']=='cloud']; nk=[d['key'] for d in N]; f0=[k for k,s in X.items() if s.f and k not in nk]; main=[k for k in f0 if k not in fam+['delve_2']]; ff=G['ff']
    def post(K): t=sum(X[k].g4 for k in K); p=np.exp(t-t.max()).sum((1,2)); return p/p.sum()/.025
    fig,a=plt.subplots(1,2,figsize=(7.1,2.75),gridspec_kw=dict(width_ratios=[1,1.05],wspace=.80)); cl=[k for k,s in X.items() if not s.f]
    for K,c,t,ls in((cl,RED,'classical, 10','-'),(main,BLU,'faint, main sample, 35','-'),(f0,GRY,'faint, nobody left out, 42','--'),(main+nk,ORA,'with three new galaxies, 38',':')): a[0].plot(ff,post(K),ls,color=c,label=t,lw=1.4)
    a[0].axvline(.31,color='k',lw=.7); a[0].text(.325,2.05,'simulated\nhaloes, 0.31',fontsize=6.2,va='bottom'); a[0].set_xlabel('share of satellites in the plane, $f$'); a[0].set_ylabel('probability density'); a[0].legend(fontsize=6.2,frameon=False,loc='upper right'); a[0].set_xlim(0,.975); a[0].set_ylim(0)
    third=json.load(open('data/lists_program3.json')); nm=['nobody left out (42)','Kallivayalil 2018, Patel 2020 (38)','the rule; Erkal & Belokurov 2020 (36)','Vasiliev 2024 present: main (35)','Battaglia 2022 (34)','Vasiliev 2024 with past (29)']
    for i in range(6):
        r=J['lists'][i]; q=third[i]; y=5-i; a[1].plot([r['lim']],[y+.1],'<',color=BLU,ms=5,label='95% limit, program 2' if i==0 else None); a[1].plot([q['lim']],[y-.1],'<',color=GRY,ms=5,label='95% limit, program 3' if i==0 else None); a[1].plot([r['f_cl']],[y+.1],'o',color=BLU,ms=3.5,label='median' if i==0 else None); a[1].plot([q['f_cl']],[y-.1],'o',color=GRY,ms=3.5); a[1].plot([r['f_cl'],r['lim']],[y+.1]*2,'-',color=BLU,lw=.8); a[1].plot([q['f_cl'],q['lim']],[y-.1]*2,'-',color=GRY,lw=.8)
        a[1].text(.64,y,'%.1f / %.1f'%(r['plus'],r['chance']),fontsize=7,va='center',ha='center')
    a[1].text(.64,5.62,'poles /\nchance',fontsize=6.5,ha='center'); a[1].set_yticks(range(6)); a[1].set_yticklabels(nm[::-1],fontsize=6.8); a[1].set_xlim(0,.72); a[1].set_ylim(-2.1,6.5); a[1].legend(fontsize=6.2,frameon=False,loc='lower left',ncol=2); a[1].set_xlabel('share $f$, plane as wide as the classical one'); fig.savefig('figures/fig2.pdf',bbox_inches='tight'); fig.savefig('figures/fig2.png',dpi=130,bbox_inches='tight')
if '3' in which:
    z=np.load('data/second_P_rule.npz'); st=json.load(open('data/steps_program2.json')); fig,a=plt.subplots(1,2,figsize=(7.1,2.7),gridspec_kw=dict(wspace=.38,width_ratios=[1.35,1])); bn=np.linspace(-6,9,46)
    a[0].hist(z['A'],bn,density=True,alpha=.55,color=GRY,label='random orbits'); a[0].hist(z['B'],bn,density=True,histtype='step',lw=1.4,color=RED,label='plane as in the DR3 fit'); a[0].axvline(float(z['M']),color='k',lw=1.3); a[0].text(float(z['M'])+.15,.31,'repaired',fontsize=7); a[0].axvline(st['first'],color=BLU,lw=1,ls='--'); a[0].text(st['first']-.12,.31,'first run',fontsize=7,ha='right',color=BLU); a[0].axvline(st['without'],color=ORA,lw=1,ls=':'); a[0].text(st['without']-.12,.35,'without Boötes V,\nLeo IV, Pegasus IV',fontsize=6.5,ha='right',color=ORA); a[0].set_ylim(0,.39); a[0].set_xlabel('$M$: support of the step from DR3 to DR4 for the plane'); a[0].set_ylabel('density'); a[0].legend(fontsize=6.5,frameon=False,loc='upper right')
    q=sorted(st['single'],key=lambda x:x[0]); q=q[:5]+q[-5:]; a[1].barh(range(10),[x[0] for x in q],color=[RED if x[0]>0 else GRY for x in q],height=.65); a[1].set_yticks(range(10)); a[1].set_yticklabels([st['names'][x[1]].replace('Bootes','Boötes') for x in q],fontsize=6.8); a[1].axvline(0,color='k',lw=.6); a[1].set_xlabel('$M$ of one galaxy alone'); fig.savefig('figures/fig3.pdf',bbox_inches='tight'); fig.savefig('figures/fig3.png',dpi=130,bbox_inches='tight')
if '4' in which:
    o=np.load('data/orbit.npz',allow_pickle=True); t=np.arange(21)*.05; fig,a=plt.subplots(1,1,figsize=(4.4,2.6))
    for nm,ls,lt in(('MW1.24+LMC','-','Galaxy $1.24\\times10^{12}\\,M_\\odot$'),('MW0.9+LMC','--','$0.9\\times10^{12}\\,M_\\odot$'),('MW1.24 no LMC',':','without the pull of the Cloud')):
        for lab,c in(('real',RED),('control',GRY)):
            h=np.array(o[f'{nm}|1|{lab}|classical 11'][0],float); g=np.array(o[f'{nm}|-1|{lab}|classical 11'][0],float); a.plot(np.r_[-t[::-1],t],np.r_[g[::-1]/g[0],h/h[0]],ls,color=c,lw=1.2,label=(('real motions, ' if lab=='real' else 'random directions, ')+lt) if nm=='MW1.24+LMC' else (lt if lab=='real' else None))
    a.set_xlabel('time from today (billion years)'); a.set_ylabel('height of the classical sheet / today'); a.axvline(0,color='k',lw=.4); a.set_ylim(.8,3.3); a.legend(fontsize=6,frameon=False,loc='upper center'); fig.savefig('figures/fig4.pdf',bbox_inches='tight'); fig.savefig('figures/fig4.png',dpi=130,bbox_inches='tight')
print('RESULT figures',which)
