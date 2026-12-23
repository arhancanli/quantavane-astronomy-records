"""Figures 1 and 2 from data/. usage: python figures.py"""
import os,json,numpy as np; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import joint as Q, make_numbers as M
R=M.R; plt.rcParams.update({'font.size':8.5,'font.family':'STIXGeneral','mathtext.fontset':'stix','pdf.fonttype':42}); g=lambda v:100*np.expm1(np.asarray(v)); c1,c2,c3,c4='#0b5394','#d1720a','#7a7a7a','#1b7f4d'
F=np.load(R+'data/first_program.npz'); S=np.load(R+'data/second_program.npz'); N9=Q.N9
fig,ax=plt.subplots(1,2,figsize=(7.1,2.85),gridspec_kw=dict(width_ratios=[1.35,1])); a=ax[0]
for i,n in enumerate(N9+['all']):
    k=-i-(n=='all')*.4
    for q,co,mk,dy in ((M.A['main']['y'] if n=='all' else M.A['single'][n]['y'],c1,'o',.14),(M.B['10 gauss']['y'] if n=='all' else M.B['single'][n]['y'],c2,'s',-.14)): a.plot(g([q[0],q[2]]),[k+dy]*2,color=co,lw=2.6 if n=='all' else 1.3); a.plot(g(q[1]),k+dy,mk,color=co,ms=5 if n=='all' else 3.6)
    if n!='all': a.plot([g(M.E[n]['y_relativity'])]*2,[k-.3,k+.3],color=c4,lw=1.6)
a.axvline(0,color='k',lw=.8,ls='--'); a.axhline(-8.7,color='.8',lw=.6); a.set_yticks([-i for i in range(9)]+[-9.4]); a.set_yticklabels(N9+['nine together'],fontsize=7.5); a.set_xlim(-85,300); a.set_ylim(-10,.6); a.set_xlabel('change of the horizon area, per cent (5 to 95)'); a.plot([],[],'o-',color=c1,ms=3.6,label='first program'); a.plot([],[],'s-',color=c2,ms=3.6,label='second program'); a.plot([],[],color=c4,lw=1.6,label='relativity expects'); a.legend(loc='lower right',fontsize=7,frameon=False,ncol=3,bbox_to_anchor=(1.01,.985),columnspacing=1.1,handlelength=1.6); a.set_title('(a)',loc='left',fontsize=9)
a=ax[1]
for J,sp,co in ((sum(F[f'main_{n}'].astype(float) for n in N9),F['spin'],c1),(sum(S[f'10_loud_{n}'].astype(float) for n in N9),np.linspace(0,.98,50),c2)):
    D=np.exp(J-J.max()); d=np.sort(D.ravel())[::-1]; cs=np.cumsum(d)/d.sum(); lv=[d[np.searchsorted(cs,q)] for q in (.9,.5)]; a.contour(sp,Q.Y,D,levels=lv,colors=co,linewidths=[1.1,1.9],linestyles=['--','-']); i,j=np.unravel_index(D.argmax(),D.shape); a.plot(sp[j],Q.Y[i],'+',color=co,ms=8,mew=1.6)
a.axhline(0,color='k',lw=.8,ls='--'); a.plot(.68,M.A['true_y'],'*',color=c4,ms=10); a.text(.03,-.09,'no growth',fontsize=7.5); a.set_ylim(-.35,1.25); a.set_xlabel('common final spin'); a.set_ylabel(r'$y=\ln$ (area after / area before)'); a.set_title('(b) the nine together',loc='left',fontsize=9); plt.tight_layout(w_pad=1.4); plt.savefig(R+'tex/fig_growth.pdf'); plt.close()
fig,ax=plt.subplots(1,2,figsize=(7.1,2.5),gridspec_kw=dict(width_ratios=[1.12,1])); a=ax[0]
for i,(t,co,l) in enumerate((('G',c4,'relativity'),('N0t',c2,'no spin, same height'),('N0m',c2,'no spin, as loud'),('N3t',c1,'spin 0.28, same height'),('N3m',c1,'spin 0.28, as loud'),('N7t',c3,'spin 0.69, same height'),('N7m',c3,'spin 0.69, as loud'))):
    k=M.K['10 '+t]; a.errorbar(k['zL'][0],-i,xerr=k['zL'][1],fmt='o',color=co,ms=4.5,lw=1.6,capsize=2.5)
    if t!='G': a.text(5.0,-i,f"{100*k['share_first']:.1f}%",va='center',ha='right',fontsize=7.5)
a.text(5.0,0,'as high:',va='center',ha='right',fontsize=7.5); a.set_yticks([-i for i in range(7)]); a.set_yticklabels(['relativity','no growth, no spin, same height','no growth, no spin, as loud','no growth, spin 0.28, same height','no growth, spin 0.28, as loud','no growth, spin 0.69, same height','no growth, spin 0.69, as loud'],fontsize=7.3); a.axvline(M.A['main']['zL'],color='k',lw=1.2); a.text(M.A['main']['zL']+.05,-6.75,'measured',fontsize=7.2); a.set_xlim(0,5.1); a.set_ylim(-7,.6); a.set_xlabel(r'$z_L$ of simulated groups of nine (mean and scatter)'); a.set_title('(a)',loc='left',fontsize=9)
a=ax[1]
for t,co,l in (('N0t',c2,'no spin, same height'),('N0m',c1,'no spin, as loud'),('N7m',c3,'spin 0.69, as loud')):
    x=[p[0] for p in M.PTS['one']]+[M.PTS['loud'][0]]; y=[p[1][t] for p in M.PTS['one']]+[M.PTS['loud'][1][t]]; a.plot(x,y,'o',color=co,ms=4.5,label='one event: '+l); a.plot(M.PTS['nine'][0],M.PTS['nine'][1][t],'s',color=co,ms=5,mfc='w',mew=1.4)
a.plot([],[],'s',color='k',mfc='w',ms=5,mew=1.4,label='the nine together'); a.plot([p[0] for p in M.PTS['many']],[p[1] for p in M.PTS['many']],'x--',color='k',lw=.8,ms=5,label='9, 18, 36 events like ours (rough)'); a.axhline(3,color='.6',lw=.7,ls=':'); a.set_xlim(6,32); a.set_ylim(-.6,4.3); a.set_yticks([0,1,2,3,4]); a.set_xlabel(r'loudness of the ring(s) from 10 $M_{\rm f}$ on'); a.set_ylabel('typical calibrated sigma'); a.legend(fontsize=6.4,frameon=False,loc='lower right',bbox_to_anchor=(1.02,-.02),labelspacing=.3); a.set_title('(b)',loc='left',fontsize=9); plt.tight_layout(w_pad=1.2); plt.savefig(R+'tex/fig_calibration.pdf'); print('figures written')
