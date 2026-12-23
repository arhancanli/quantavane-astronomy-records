"""Figures 1 and 2 from ../data/numbers.json, ../data/pseudo.npz and ../data/lvk_public_quantiles.csv"""
import json,os,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; N=json.load(open(R+'data/numbers.json')); P=np.load(R+'data/pseudo.npz')
plt.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral','Times New Roman'],'mathtext.fontset':'stix','font.size':9,'axes.linewidth':.7,'pdf.fonttype':42})
c1,c2,c3,cg='#14507a','#c8611a','#7d8a92','#444444'; ev=list(N['first, single'])
SECOND=N['second key']
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.9),gridspec_kw=dict(width_ratios=[1.75,1],wspace=.05)); y=np.arange(len(ev))[::-1]
for key,col,mk,off,lab in (('first, single',c1,'o',.22,'first program, whole signal'),('second, single',c2,'s',0,'second program, whole signal'),('third, single',c3,'^',-.22,'damped tone only, from 10 $M$')):
    v=np.array([N[key][e] for e in ev]); a.errorbar(v[:,1],y+off,xerr=[v[:,1]-v[:,0],v[:,2]-v[:,1]],fmt=mk,ms=4,lw=1.1,color=col,label=lab)
a.axvline(0,color='k',lw=.7); a.set_yticks(y); a.set_yticklabels([e.replace('_',r'$\_$') for e in ev],fontsize=8); a.set_xlim(-.85,2); a.set_ylim(-.6,len(ev)+1.15); a.set_xlabel(r'change of the damping time, $\delta\tau$ (90% intervals)'); a.legend(loc='upper right',fontsize=7.6,frameon=False,borderaxespad=.2); a.text(.02,.975,'(a) single events',transform=a.transAxes,va='top',fontsize=9)
rows=[('LVK, 31 earlier events',.07,.05/1.645,.06/1.645,cg,'D')]+[(l,N[k]['corrected'],N[k]['error'],N[k]['error'],c,m) for l,k,c,m in (('first program','first, catalogue loudness',c1,'o'),('first, quieter signals','first, measured loudness',c1,'o'),('second program',SECOND,c2,'s'),('second, frozen way','second, frozen way',c2,'s'),('damped tone, 7 $M$','third, from 7 M',c3,'^'),('damped tone, 10 $M$','third, from 10 M',c3,'^'),('damped tone, 13 $M$','third, from 13 M',c3,'^'))]
for i,(l,x,lo,hi,c,m) in enumerate(rows): yy=len(rows)-1-i; b.errorbar(x,yy,xerr=[[lo],[hi]],fmt=m,ms=4.5,lw=1.2,color=c,mfc=c if l in ('LVK, 31 earlier events','first program','second program') else 'white'); b.text(1.02,yy,l,fontsize=8,va='center',transform=b.get_yaxis_transform())
b.plot([0,0],[-1,len(rows)-.55],color='k',lw=.7); b.set_yticks([]); b.set_ylim(-.6,len(rows)-.1); b.set_xlim(-.45,.6); b.set_xlabel(r'joint $\delta\tau$, corrected (1$\sigma$)'); b.text(.03,.975,'(b) nine events together',transform=b.transAxes,va='top',fontsize=9)
fig.savefig(R+'tex/fig_events.pdf',bbox_inches='tight')
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.75),gridspec_kw=dict(wspace=.24)); k=lambda s: s.replace(', ','__').replace(' ','_'); g=np.arange(-.4,.6,.02)
for key,c,l in (('first, catalogue loudness',c1,'first program'),(SECOND,c2,'second program')):
    a.hist(P[k(key)]-0,bins=g,density=True,histtype='stepfilled',alpha=.28,color=c); a.hist(P[k(key)],bins=g,density=True,histtype='step',color=c,lw=1.1,label=l); a.axvline(N[key]['x'][1],color=c,lw=1.6,ls='--')
a.set_xlim(-.3,.45); a.set_xlabel(r'joint $\delta\tau$ before the correction'); a.set_ylabel('density of simulated catalogues'); a.set_ylim(0,a.get_ylim()[1]*1.22); a.legend(fontsize=7.6,frameon=False,loc='upper left'); a.text(.98,.965,'(a)',transform=a.transAxes,va='top',ha='right')
w=np.concatenate([P['wm_gr'],P['wm_grm']],1); L=P['wm_lvk']; b.plot(w[0],w[1],'.',ms=4,color=c1,alpha=.45,label='simulated, relativity true'); b.plot(L[0],L[1],'D',ms=3.6,mfc='white',color=cg,label='33 public LVK posteriors')
o=np.argsort(w[0]); q=np.array_split(o,6); b.plot([w[0][i].mean() for i in q],[w[1][i].mean() for i in q],'-',color=c1,lw=1.8,label='mean of the simulated ones'); b.axhline(0,color='k',lw=.7); b.set_xlabel(r'width of the 90% interval of $\delta\tau$'); b.set_ylabel(r'median of $\delta\tau$'); b.set_ylim(-.7,2.15); b.set_xlim(0,2.35); b.legend(fontsize=7.6,frameon=False,loc='upper left',ncol=1); b.text(.98,.965,'(b)',transform=b.transAxes,va='top',ha='right')
fig.savefig(R+'tex/fig_cats.pdf',bbox_inches='tight'); print('figures written')
