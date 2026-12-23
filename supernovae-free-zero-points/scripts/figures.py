"""The four figures of the paper, from the tables and logs of this package. python figures.py"""
import os,csv,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from paper_numbers import values,ROOT
V={k:v[0] for k,v in values().items()}; F=lambda k:float(V[k]); O=os.path.join(ROOT,'tex',''); T=os.path.join(ROOT,'tables',''); D3=os.path.join(ROOT,'analysis','third','data','')
plt.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix','font.size':9,'axes.linewidth':.7,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'legend.frameon':False,'pdf.fonttype':42})
BL,OR,GR,BK,PU='#0072B2','#D55E00','#8C8C8C','black','#6A3D9A'
# ---- 1 contours
c=np.load(D3+'contours.npz'); w0,wa=c['w0'],c['wa']
def lev(h,p=(.68,.95)): s=np.sort(h.ravel())[::-1]; q=np.cumsum(s)/s.sum(); return [s[np.searchsorted(q,x)] for x in p][::-1]
f,ax=plt.subplots(figsize=(3.75,3.45)); a,b=lev(c['desi_cmb']); ax.contourf(w0,wa,c['desi_cmb'].T,[a,b,1],colors=['#DDDDDD','#BBBBBB'])
from matplotlib.lines import Line2D; from matplotlib.patches import Patch
ax.contour(w0,wa,c['with_dovekie_as_published'].T,lev(c['with_dovekie_as_published']),colors=OR,linestyles='--',linewidths=1.1); ax.contour(w0,wa,c['with_sn_codes'].T,lev(c['with_sn_codes']),colors=BL,linewidths=1.4)
ax.plot(-1,0,'k+',ms=10,mew=1.6); ax.plot(-.552,-1.266,'kx',ms=6,mew=1.3); ax.plot(-.90,-.34,'o',ms=4.5,mfc='white',mec=BK); ax.plot([-1.3,.3],[.3,-1.3],color=GR,lw=.7,ls=':'); ax.text(-.27,-.66,'$w_0+w_a=-1$',fontsize=8,color='#555555',rotation=-15)
ax.set_xlim(-1.28,.12); ax.set_ylim(-3,.9); ax.set_xlabel('$w_0$'); ax.set_ylabel('$w_a$')
ax.legend(handles=[Patch(color='#BBBBBB',label='DESI DR2 + CMB, no supernovae'),Line2D([],[],color=BL,lw=1.4,label='+ supernovae, 20 free zero points'),Line2D([],[],color=OR,ls='--',lw=1.1,label='+ DES-Dovekie as published'),Line2D([],[],color='k',marker='+',ls='',ms=8,mew=1.6,label='constant'),Line2D([],[],color='k',marker='x',ls='',ms=5,label='best fit of DESI + CMB'),Line2D([],[],color='k',marker='o',mfc='white',ls='',ms=4.5,label='weak change $(-0.90,-0.34)$')],fontsize=6.9,loc='lower left',handlelength=1.5,labelspacing=.35)
plt.tight_layout(pad=.4); plt.savefig(O+'fig_plane.pdf'); plt.close()
# ---- 2 residuals
R=list(csv.DictReader(open(T+'binned_residuals.csv'))); C=list(csv.DictReader(open(T+'binned_residual_curves.csv'))); f,ax=plt.subplots(2,2,figsize=(6.9,3.9),sharey=True)
for X,(s,t) in zip(ax.ravel(),(('DES','DES, 1,623'),('Pan-STARRS','Pan-STARRS: deep fields and Foundation, 442'),('SDSS','SDSS, 321'),('SNLS','SNLS, 160'))):
    r=[x for x in R if x['survey']==s]; X.axhline(0,color=BK,lw=1.1,label='constant'); 
    for k,col,ls,lb in(('centre',OR,'-','best fit of DESI + CMB $(-0.55,-1.27)$'),('weak',BL,'--','weak change $(-0.90,-0.34)$')): q=[(float(x['redshift']),float(x['curve_mmag'])) for x in C if x['survey']==s and x['model']==k]; X.plot(*zip(*q),color=col,ls=ls,lw=1.3,label=lb)
    X.errorbar([float(x['redshift']) for x in r],[float(x['residual_mmag']) for x in r],[float(x['error_mmag']) for x in r],fmt='o',ms=3.6,color='#333333',ecolor=GR,elinewidth=1,capsize=1.5); X.set_title(t,fontsize=8.8,pad=3); X.set_ylim(-82,82)
for X in ax[1]: X.set_xlabel('redshift')
for X in ax[:,0]: X.set_ylabel('fainter than constant (mmag)',fontsize=8.5)
ax[0,0].legend(fontsize=7.4,loc='lower left',labelspacing=.2); plt.tight_layout(pad=.4,h_pad=.8,w_pad=1.6); plt.savefig(O+'fig_residuals.pdf'); plt.close()
# ---- 3 mock universes
a=np.load(D3+'mock_constant.npy'); b=np.load(D3+'mock_changing.npy'); f,ax=plt.subplots(figsize=(3.05,3.45)); bn=np.arange(-6,40.1,1); ax.axvspan(-2.3,2.3,color='#EEEEEE',lw=0); ax.hist(a,bn,color=BL,alpha=.65,label='constant'); ax.hist(np.clip(b,None,39.9),bn,color=OR,alpha=.6,label='changing (DESI + CMB)'); ax.axvline(F('S3.A'),color=BK,lw=1.6); ax.annotate('real sky',(F('S3.A'),2600),(4.5,2600),fontsize=8,va='center',arrowprops=dict(arrowstyle='->',lw=.7))
ax.set_yscale('log'); ax.set_ylim(.7,7000); ax.set_xlim(-6,40); ax.set_xlabel('$\\ln B$ (last bin: 39 and more)'); ax.set_ylabel('number'); ax.legend(fontsize=7.4,loc='upper right',bbox_to_anchor=(1,.93)); plt.tight_layout(pad=.4); plt.savefig(O+'fig_mocks.pdf'); plt.close()
# ---- 4 all choices
G=[('Frozen: main number, six variants, two halves',[('main: 20 survey codes','S1.A',1),("a: DESI's own CMB prior",'S1d.A',1),('b: corrected host masses in Pantheon+','S1.Hoyt',1),('c: DES five-year distances','S1.old',1),('d: without space-telescope codes','S1.nohst',1),('e: Pantheon+ alone','S1.ppcode',1),('f: narrower priors','S1.narrow',1),('DES alone','S1.des',1),('all others alone','S1.rest',1)]),
('One zero point per list, as published',[('DES five-year (superseded)','S1.pubDes',1),('Union3','S1.pubU',1),('DES-Dovekie','S1.pubDov',1),('Union3.1','S1.pubUU',1),('Pantheon+','S1.pubPP',1)]),
('Other splits (after opening)',[('one free step, Dovekie list','U.Dov.step',0),('11 telescopes','T3.A',0),('11 telescopes, without DES','T3.rest',0),('Pan-STARRS alone, near and far','S3.PSF',0),('DES by season','D.season',0),('DES by field','D.field',0)]),
('Priors on $w_0,w_a$ (after opening)',[('box $\\pm0.25$, $\\pm1$','S3.box2',0),('box $\\pm0.1$, $\\pm0.4$','S3.box3',0),('no phantom','S3.noph',0)]),
('Selection correction (after opening)',[('DES correction halved','C.all5',0),('DES correction off','C.all0',0),('DES off, DES alone','C.des0',0),('DES and Pantheon+ off','C.both',0),('the same, 11 telescopes','C.bothT',0)])]
f,ax=plt.subplots(figsize=(6.6,5.3)); y=0; yt=[]; yl=[]; ax.axvspan(-2.3,2.3,color='#EEEEEE',lw=0); ax.axvline(0,color=GR,lw=.8)
for t,L in G:
    ax.text(-.745,y,t,fontsize=8.6,fontweight='bold',va='center',clip_on=False,transform=ax.get_yaxis_transform()); y-=1
    for n,k,z in L: ax.plot(F(k),y,'o',ms=5,color=BL if z else 'white',mec=BL,mew=1.2); ax.text(5.85,y,('$%s$'%V[k]),fontsize=8,va='center',ha='right'); ax.text(-.72,y,n,fontsize=8.2,va='center',clip_on=False,transform=ax.get_yaxis_transform()); y-=1
    y-=.35
ax.set_ylim(y+.6,.7); ax.set_xlim(-5,6); ax.set_yticks([]); ax.set_xlabel('$\\ln B$:  negative favours a constant, positive a changing dark energy'); plt.subplots_adjust(left=.43,right=.985,top=.99,bottom=.075); plt.savefig(O+'fig_choices.pdf'); plt.close(); print('figures written')
