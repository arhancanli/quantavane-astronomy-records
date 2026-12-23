"""Figures of the paper.  python code/figures.py -> figures/fig1.pdf, fig2.pdf, fig3.pdf (and .png)"""
from tips_lib import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':9,'font.family':'serif','mathtext.fontset':'stix','axes.linewidth':.7,'legend.frameon':False}); f=float; uas='µas'
def save(n): plt.tight_layout(); plt.savefig(FIG+n+'.pdf',metadata={'CreationDate':None}); plt.savefig(FIG+n+'.png',dpi=160); plt.close()
# 1: residuals and tracers
fig,ax=plt.subplots(1,2,figsize=(7.4,3.3),gridspec_kw=dict(width_ratios=(1.25,1)))
for n,(p,e) in X.items():
    m=1e3/f(C[n]['d_bv']); s=math.sqrt(e*e+25+(m*f(C[n]['ed_bv'])/f(C[n]['d_bv']))**2); r=n=='6366'; h=n in G24; ax[0].errorbar(m,p-m,s,fmt='s' if r else 'o',ms=4,c='tab:red' if r else 'k',mfc=('tab:red' if r else 'k') if h or r else 'w',lw=.7,mew=.7)
t=np.linspace(40,430,50); ax[0].axhspan(.5,4.5,color='tab:blue',alpha=.2,lw=0,label='common offset $+2.5\\pm2$'); ax[0].plot(t,2.5+t*(10**-.02-1),'k:',lw=.9,label='all clusters 0.1 mag farther'); ax[0].axhline(0,c='.6',lw=.6); ax[0].text(278,-17.5,'NGC 6366',color='tab:red',ha='right'); ax[0].set(xlabel=f'parallax expected from the published distance ({uas})',ylabel=f'Gaia DR4 minus expected ({uas})',ylim=(-21,27)); ax[0].legend(loc='upper right',fontsize=7.5)
O=rows('offset_tracers.csv'); y=np.arange(len(O))[::-1]; ax[1].axvspan(.5,4.5,color='tab:blue',alpha=.2,lw=0); ax[1].axvline(0,c='.6',lw=.6)
for o,k in zip(O,y): own='this work' in o['source']; ax[1].errorbar(f(o['offset_uas']),k,xerr=f(o['e_offset_uas']) if o['e_offset_uas'] else None,fmt='o' if own else 'D',ms=4,c='k' if own else 'tab:green',lw=.8)
ax[1].set_yticks(y,[o['tracer'].replace('31 clusters against BV21 distances','(the 31 clusters themselves)') for o in O],fontsize=7); ax[1].set(xlabel=f'left after the correction ({uas})',xlim=(-1.5,7)); save('fig1')
# 2: what the limit depends on
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); B=rows('limits_by_offset.csv'); E=rows('limits_by_error.csv'); c=dict(S='k',G='tab:orange'); nm=dict(S='response of S20',G='response of G26')
for k in 'SG':
    for n,ls in(('24','-'),('27','--')): b=[r for r in B if r['clusters']==n]; ax[0].plot([f(r['offset_uas']) for r in b],[f(r[k+'_limit']) for r in b],c=c[k],ls=ls,label=f'{n} clusters, {nm[k]}')
    ax[1].plot([f(r['common_error_mag']) for r in E],[f(r[k+'_limit']) for r in E],c=c[k],label=nm[k]); ax[1].plot([f(r['common_error_mag']) for r in E],[f(r[k+'_expected']) for r in E],c=c[k],ls=':',label='the same, expected without axions')
ax[0].axvspan(.5,4.5,color='tab:blue',alpha=.2,lw=0); ax[0].set(xlabel=f'common parallax offset ({uas}, each $\\pm2$)',ylabel='95% limit on $g_{ae}/10^{-13}$',ylim=(.4,1.8),xlim=(-1,6)); ax[0].legend(fontsize=7,loc='lower right')
s=shift(G24,2.5,2)[1]
for x,l in((math.hypot(s,.023),'a'),(math.hypot(s,.038),'b'),(math.hypot(s,.038,.04),'c')): ax[1].axvline(x,c='.75',lw=.7); ax[1].text(x+.001,.45,l,fontsize=8,color='.35')
ax[1].axhline(.64,c='tab:green',lw=.8); ax[1].text(.139,.66,'0.64 (G26)',color='tab:green',fontsize=7,ha='right'); ax[1].set(xlabel='common error of distance, theory and bolometry (mag)',ylim=(.4,2.3),xlim=(.02,.14)); ax[1].legend(fontsize=7,loc='upper left'); save('fig2')
# 3: the tips
fig,ax=plt.subplots(figsize=(5.2,3.1)); s=shift(G24,2.5,2)[0]
for r in rows('tips.csv'):
    if r['hot']=='0': ax.errorbar(f(r['mh']),f(r['mt'])-s-f(r['mth']),[[f(r['lo'])],[f(r['up'])]],fmt='o',ms=4,c='k',lw=.7)
h=np.linspace(-2.05,-.45,40); ax.axhline(0,c='tab:blue',lw=1,label='standard cooling')
for g,ls in((.64,'-.'),(1.2,'-'),(2.,'--')): ax.plot(h,[-resp(m,'S20',g)[0] for m in h],c='tab:red',ls=ls,lw=1,label='with axions, $g_{13}=%g$'%g)
ax.errorbar(-.5,-.55,math.hypot(shift(G24,2.5,2)[1],.038,.04),fmt='none',c='tab:blue',lw=2,capsize=3); ax.text(-.53,-.55,'error common to all',ha='right',va='center',fontsize=7.5,color='tab:blue'); ax.set(ylim=(1.6,-1.15),xlabel='metallicity [M/H]',ylabel='tip, observed minus predicted (mag)\nfainter $\\leftarrow\\;\\;\\rightarrow$ brighter'); ax.legend(fontsize=7,ncol=2,loc='lower right'); save('fig3')
