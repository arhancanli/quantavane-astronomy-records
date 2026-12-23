"""The three figures of the paper, from the tables in data/ only."""
import csv,math,os,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H=os.path.dirname(os.path.abspath(__file__)); O=H+'/../data/'; X=H+'/../tex/'; f=float; rd=lambda k:list(csv.DictReader(open(O+k)))
plt.rcParams.update({'font.size':9,'font.family':'serif','mathtext.fontset':'stix','axes.linewidth':.7,'legend.frameon':False}); uas=r'$\mu$as'
R={r['key']:r for r in rd('results.csv')}
# 1: H0 for each treatment, and against the assumed shift
fig,ax=plt.subplots(1,2,figsize=(7.2,3.75),gridspec_kw=dict(width_ratios=[1.25,1],wspace=.08)); A=ax[0]
L=[('riess2022','DR3, published'),('dr3','DR3, prior 0 $\\pm$ 10'),None,('prior10','DR4, prior 0 $\\pm$ 10'),('free','DR4, no prior'),('own5','DR4, own clusters, 5'),('giants5','DR4, giants, 5 (quoted)'),('giants3','DR4, giants, 3'),('fixed0','DR4, no shift allowed'),None,('p1_giants3','first program, giants, 3'),('p1_giants5','first program, giants, 5'),('p1_prior10','first program, prior 0 $\\pm$ 10'),None,('no_milky_way','no Milky Way at all')]
y=len(L); T=[]
for l in L:
    y-=1
    if l is None: continue
    r=R[l[0]]; c='C3' if l[0]=='giants5' else '0.45' if 'DR3' in l[1] or l[0]=='no_milky_way' else 'C0'
    A.errorbar(f(r['H0_three_anchors']),y+.14,xerr=f(r['e_H0']),fmt='o',ms=4,color=c,capsize=2,lw=1); T.append((y,l[1]))
    if r['H0_milky_way_alone']: A.errorbar(f(r['H0_milky_way_alone']),y-.18,xerr=f(r['e_H0_mw']),fmt='s',ms=3,mfc='w',color=c,capsize=2,lw=.8)
A.axvspan(66.9,67.9,color='C2',alpha=.3,lw=0); A.text(67.4,len(L)-.6,'Planck',ha='center',va='bottom',fontsize=8,color='C2'); A.set_yticks([t[0] for t in T]); A.set_yticklabels([t[1] for t in T],fontsize=8); A.set_xlabel('$H_0$ (km s$^{-1}$ Mpc$^{-1}$)'); A.set_xlim(66.4,75.2); A.set_ylim(-.7,len(L)+.3)
A.plot([],[],'ko',ms=4,label='three anchors'); A.plot([],[],'ks',mfc='w',ms=3.5,label='Milky Way alone'); A.legend(fontsize=7,loc='lower left',handletextpad=.2,bbox_to_anchor=(.12,-.01))
B=ax[1]; K=[('fixed0',0.),('fixed14',14.),('fixed27',26.7),('fixed34',34.3),('fixed45',45.05)]; x=np.array([k[1] for k in K]); h=np.array([f(R[k[0]]['H0_three_anchors']) for k in K]); e=np.array([f(R[k[0]]['e_H0']) for k in K]); w=np.array([f(R[k[0]]['H0_milky_way_alone']) for k in K])
B.fill_between(x,h-e,h+e,color='C0',alpha=.2,lw=0); B.plot(x,h,'C0-',label='three anchors'); B.plot(x,w,'C0--',lw=1,label='Milky Way alone'); B.axhspan(66.9,67.9,color='C2',alpha=.3,lw=0); B.text(1,67.4,'Planck',va='center',fontsize=8,color='C2')
yb=74.9
for lab,v,s,c in (('giants, this work',.1,math.hypot(.8,5),'C3'),('Cepheid fit, no prior',f(R['free']['shift_uas']),f(R['free']['e_shift_uas']),'C0'),('Gaia pulsator paper',14,2.,'0.3'),('good binaries',26.67,9.9,'0.3')):
    B.errorbar(v,yb,xerr=s,fmt='d',ms=4,color=c,capsize=2,lw=1); B.text(v+s+1 if v<20 else v-s-1,yb if v<20 else yb,lab,va='center',ha='left' if v<20 else 'right',fontsize=7,color=c); yb-=.42
B.set_xlabel('leftover shift of the Cepheid parallaxes ('+uas+')'); B.set_ylim(66.4,75.3); B.set_xlim(-6,50); B.yaxis.tick_right(); B.yaxis.set_label_position('right'); B.set_ylabel('$H_0$ (km s$^{-1}$ Mpc$^{-1}$)'); B.legend(fontsize=7,loc='lower left',bbox_to_anchor=(0,.17)); fig.savefig(X+'fig_h0.pdf',bbox_inches='tight'); plt.close()
# 2: star tests against magnitude
fig,ax=plt.subplots(1,2,figsize=(7.2,3.1),sharey=False,gridspec_kw=dict(wspace=.28)); A=ax[0]
for k,c,o,l in (('giants_dr3.csv','0.55',-.07,'DR3'),('giants_dr4.csv','C3',.07,'DR4')):
    G=rd(k); g=np.array([f(r['G']) for r in G]); d=np.array([f(r['minus_cluster_uas']) for r in G]); s=np.array([f(r['e_difference_uas']) for r in G])
    for a,b in ((6,8),(8,8.75),(8.75,9.5),(9.5,10.1),(10.1,10.45),(10.45,10.8)):
        q=(g>=a)&(g<b)&(abs(d)<150); w=s[q]**-2; m=np.average(d[q],weights=w); 
        for _ in range(5): z=abs(d[q]-m)<3.5*np.hypot(s[q],8); m=np.average(d[q][z],weights=w[z])
        r=np.sqrt(np.sum((w[z]*(d[q][z]-m))**2))/w[z].sum(); A.errorbar(np.median(g[q])+o,m,yerr=r,fmt='o',ms=4,color=c,capsize=2,lw=1,label=l if a==6 else None)
A.axhspan(-5,5,color='C3',alpha=.1,lw=0); A.axhline(0,color='k',lw=.6); A.axhline(14,color='0.3',ls='--',lw=.9); A.set_xlim(6.4,10.95); A.text(6.5,14.6,'+14, Gaia pulsator paper',fontsize=7.5); A.set_xlabel('$G$ of the red giants'); A.set_ylabel('bright minus faint members ('+uas+')'); A.set_ylim(-20,24); A.legend(fontsize=8,loc='lower right')
B=ax[1]
for r in rd('cepheids_in_clusters.csv'):
    if r['sample']=='no': continue
    p=r['sample']=='primary'; hs=r['hst_photometry']=='yes'; B.errorbar(f(r['G']),f(r['cepheid_minus_cluster_dr4_uas']),yerr=f(r['e_difference_uas']),fmt='o' if hs else 's',ms=4,color='C0' if p else '0.7',mfc=None if hs else 'w',lw=.8,capsize=0,zorder=3 if p else 1)
M={}
import json; M=json.load(open(O+'numbers.json')); v=lambda k:f(M[k])
B.set_ylim(-150,92); B.axhspan(v('tPr')-math.hypot(v('etPr'),5),v('tPr')+math.hypot(v('etPr'),5),color='C0',alpha=.18,lw=0); B.axhline(0,color='k',lw=.6); B.axhline(14,color='0.3',ls='--',lw=.9); B.set_xlabel('$G$ of the Cepheids'); B.set_ylabel('Cepheid minus its cluster ('+uas+')')
for c,mf,mk,l in (('C0','C0','o','HST photometry'),('C0','w','s','other'),('0.7','0.7','o','membership below 0.10')): B.plot([],[],mk,color=c,mfc=mf,ms=4,label=l)
B.legend(fontsize=7,loc='lower left',handletextpad=.1); fig.savefig(X+'fig_stars.pdf',bbox_inches='tight'); plt.close()
# 3: every estimate of the leftover shift
s5=lambda e:math.hypot(e,5)
E=[('h','This work, bright against faint stars'),('giants in 264 clusters',v('tGi'),v('etGi'),s5(v('etGi'))),('giants, weighted like the Cepheids',v('tGiW'),v('etGiW'),s5(v('etGiW'))),('Cepheids minus own cluster (27)',v('tPr'),v('etPr'),s5(v('etPr'))),('the same, full sample (32)',v('tFu'),v('etFu'),s5(v('etFu'))),('h','This work, not limited to bright against faint'),('faint members, LMC and NGC 4258 scale',v('tAnc'),v('etAnc'),v('etAnc')),('quasars, |b| < 10 deg',v('tQl'),v('etQl'),s5(v('etQl'))),('quasars, |b| < 5 deg',v('tQp'),v('etQp'),s5(v('etQp'))),('Cepheids, LMC and NGC 4258 scale',v('tLmc'),v('etLmc'),v('etLmc')),('Cepheids, luminosity free',v('sFree'),v('esFree'),v('esFree')),('h','Published'),('Gaia pulsator paper',14.,2.,2.),('orbital binaries, all 138',45.05,6.78,6.78),('orbital binaries, 40 good',26.67,9.9,9.9),('VLBI, 89 sources',-13.2,7.13,7.13),('HST parallaxes, 63 stars',.39,13.13,13.13)]
fig,A=plt.subplots(figsize=(5.9,3.9)); y=len(E); tk=[]
for r in E:
    y-=1
    if r[0]=='h': tk.append((y,r[1],1)); continue
    c='0.3' if y<5 else 'C3' if y>len(E)-6 else 'C0'; A.errorbar(r[1],y,xerr=r[3],fmt='none',ecolor=c,lw=.8,capsize=2); A.errorbar(r[1],y,xerr=r[2],fmt='o',ms=4,color=c,lw=2.2); tk.append((y,r[0],0))
A.axvline(0,color='k',lw=.6); A.axvline(14,color='0.3',ls='--',lw=.8); A.set_yticks([t[0] for t in tk]); A.set_yticklabels([t[1] for t in tk],fontsize=8); [l.set_style('italic') for l,t in zip(A.get_yticklabels(),tk) if t[2]]; A.tick_params(axis='y',length=0); A.set_xlabel('corrected DR4 parallax too large by ('+uas+')'); A.set_xlim(-24,56); fig.savefig(X+'fig_shift.pdf',bbox_inches='tight')
