"""Figures of the paper: fig1 (sizes against mass; offsets), fig2 (posterior of the share; limit against ring size)"""
import os,sys,math; W=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,W); 
from third_size import *; import csv,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; OUT=sys.argv[1] if len(sys.argv)>1 else W+'/../paper'
plt.rcParams.update({'font.size':9,'font.family':'serif','mathtext.fontset':'stix','axes.linewidth':.7,'xtick.direction':'in','ytick.direction':'in'})
S=A.S; C=A.C; y,se=yz(S); yc,sc=yz(C); q=dirs(200); D=gain(q,SAT); YY=np.r_[y,yc]; XX=np.r_[dm(S),dm(C)]; cf=np.linalg.lstsq(XX,YY,rcond=None)[0]; s0=.101
f,ax=plt.subplots(1,2,figsize=(7.1,3.15),gridspec_kw=dict(width_ratios=(1.45,1)))
a=ax[0]; m=np.geomspace(.28,14,200); l=np.log10(m); r=np.exp(np.c_[np.ones(200),l,l**2]@cf[:3]); lo,me,hi=np.quantile(D,[.16,.5,.84])
a.fill_between(m,r*math.exp(lo),r*math.exp(hi),color='tab:red',alpha=.13,lw=0); a.plot(m,r*math.exp(D.mean()),color='tab:red',ls='--',lw=1.1,label="the same planets with a copy of Saturn's rings")
a.fill_between(m,r*math.exp(-s0),r*math.exp(s0),color='0.85',lw=0); a.plot(m,r,'k-',lw=1,label='relation, 10 Earths of starlight')
a.plot([p['M'] for p in C],np.exp(yc),'o',ms=2.6,mfc='none',mec='0.45',mew=.6,label='52 hot giants (control)')
a.errorbar([p['M'] for p in S],[p['R'] for p in S],yerr=[p['er']*p['R'] for p in S],fmt='o',ms=3.2,color='tab:blue',lw=.7,label='60 cool giants')
for p in S:
    n=p['name']; 
    if n in('Kepler-87 b','TOI-4465 b','TOI-7025 b','Kepler-849 b'): a.annotate(n,(p['M'],p['R']),xytext=(5,4) if n!='Kepler-849 b' else (-14,-10),textcoords='offset points',fontsize=7) if n!='TOI-7025 b' else a.annotate(n,(p['M'],p['R']),xytext=(-46,5),textcoords='offset points',fontsize=7)
a.set_xscale('log'); a.set_xlim(.28,14); a.set_ylim(.55,2.12); a.set_xticks([.3,1,3,10]); a.set_xticklabels(['0.3','1','3','10']); a.set_xlabel('mass (Jupiter masses)'); a.set_ylabel('apparent radius (Jupiter radii)'); a.legend(fontsize=6.8,loc='upper left',frameon=False)
a=ax[1]; z=y-dm(S)@cf; b=np.arange(-.45,.8,.075); rg=np.random.default_rng(1); sim=rg.choice(D,60000)+rg.normal(size=60000)*np.hypot(s0,np.median(se))
a.hist(z,b,color='tab:blue',alpha=.75,label='60 cool giants'); a.hist(sim,b,weights=np.full(60000,1e-3),histtype='step',color='tab:red',lw=1.3,label='if all had such a ring'); a.set_xlabel(r'ln (radius / relation)'); a.set_ylabel('planets'); a.legend(fontsize=6.8,frameon=False,loc='upper right'); a.set_ylim(0,31)
f.tight_layout(); f.savefig(OUT+'/fig1.pdf'); f.savefig(OUT+'/fig1.png',dpi=150)
f,ax=plt.subplots(1,2,figsize=(7.1,3.0)); a=ax[0]; P=np.genfromtxt(W+'/../data/posterior.csv',delimiter=',',names=True); d=P['share'][1]; 
a.semilogy(100*P['share'],P['p_60_alone']/d/100,color='tab:orange',lw=1.3,label='60 cool giants alone'); a.semilogy(100*P['share'],P['p_with_control']/d/100,'k-',lw=1.3,label='with 52 hot giants'); a.set_ylim(1e-7,1); a.set_xlim(0,100); a.set_xlabel("share of planets with a copy of Saturn's rings (per cent)"); a.set_ylabel('probability per per cent'); a.legend(fontsize=7,frameon=False,loc='upper center'); a.text(86,3e-4,'second solution:\nall ringed',ha='right',fontsize=7,color='tab:orange')
a=ax[1]; T=np.genfromtxt(W+'/../data/limits_by_ring_size.csv',delimiter=',',names=True); x=T['outer_edge']
a.axvspan(1.74,1.95,color='0.88',lw=0)
for k,c,l in (('const03','tab:orange','blocks 30 per cent'),('const05','tab:blue','blocks half'),('const10','k','blocks all light')): a.plot(x,100*T[k],'o-',ms=3,lw=1.1,color=c,label=l)
a.plot([2.27],[6.6],'*',ms=11,color='tab:red',label="Saturn's rings (6.6)"); a.set_yscale('log'); a.set_ylim(4,110); a.set_yticks([5,10,20,50,100]); a.set_yticklabels(['5','10','20','50','100']); a.minorticks_off(); a.set_xlabel('outer edge of the ring (planet radii)'); a.set_ylabel('95% limit on the share (per cent)'); a.legend(fontsize=6.8,frameon=False,loc='upper right'); 
f.tight_layout(); f.savefig(OUT+'/fig2.pdf'); f.savefig(OUT+'/fig2.png',dpi=150)
o=np.sort(z); print('scatter %.3f mean %.3f largest %.3f; relation'%(z.std(),z.mean(),o[-1]),np.round(cf,3),'median error',round(float(np.median(se)),3))
# tides for the control planets
G=6.674e-11; g=lambda k:np.array([p[k] for p in C]); M,ax_,Ms=map(g,('M','a','Ms')); Rm=np.exp(dm(C)@cf); e=np.nan_to_num(g('e')); mp=M*1.898e27; rp=Rm*7.1492e7; ms=Ms*1.989e30; aa=ax_*1.496e11*np.sqrt(1-e**2); t=.26*mp*rp**2*1.76e-4/(1.5*G*ms**2*rp**5/aa**6)/3.156e7*1e5; print('control: time to lose the tilt, Q/k2 1e5: median %.2g yr, longest %.2g yr; below 1 Gyr %d, below 0.1 Gyr %d of %d; Q/k2 1e6 below 1 Gyr %d'%(np.nanmedian(t),np.nanmax(t),(t<1e9).sum(),(t<1e8).sum(),len(t),(10*t<1e9).sum()),'periods',round(min(p['P'] for p in C),1),round(max(p['P'] for p in C),1))
print('RESULT figures done')
