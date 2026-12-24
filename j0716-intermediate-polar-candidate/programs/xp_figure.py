"""Figure 4: the Gaia spectrum of the star beside known stars, and the strength of H alpha by kind.
usage: python xp_figure.py      reads data/, tables/xp_indices.csv, results/, writes tex/fig4.pdf"""
import os,csv,json,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as pl
from xp_index import W,STAR
pl.rcParams.update({'font.family':'serif','font.size':8,'axes.linewidth':.6,'mathtext.fontset':'stix','xtick.direction':'in','ytick.direction':'in','legend.frameon':False,'pdf.fonttype':42})
H=os.path.dirname(os.path.abspath(__file__)); P=lambda *a: os.path.join(H,'..',*a); L=lambda n: {r['source_id']:np.array([float(r['f%d'%x]) for x in W]) for r in csv.DictReader(open(P('data',n)))}; F,G=L('xp_spectra.csv'),L('xp_spectra_short.csv'); S={r['source_id']:r for r in csv.DictReader(open(P('data','xp_stars.csv')))}; e=np.array([float(x) for x in json.load(open(P('results','xp_star_errors.json')))['flux_error'].values()]); T=list(csv.DictReader(open(P('tables','xp_indices.csv'))))
fg,ax=pl.subplots(1,3,figsize=(7.3,4.0),gridspec_kw=dict(width_ratios=[1.,1.3,.8],wspace=.42)); q=ax[0]; f=F[STAR]*1e18; k=(W>=390)&(W<=900)
q.fill_between(W[k],(F[STAR]-e)[k]*1e18,(F[STAR]+e)[k]*1e18,color='.8',lw=0); q.plot(W[k],f[k],'k-',lw=.9,label='all basis functions'); q.plot(W[k],G[STAR][k]*1e18,'-',color='#2060a0',lw=.8,label='useful ones only')
for x,n in ((434.0,r'H$\gamma$'),(486.1,r'H$\beta$'),(656.3,r'H$\alpha$')): q.axvline(x,color='#c03020',lw=.5,ls=':'); q.text(x+(3 if x>450 else -4),f[k].max()*1.12,n,ha='left' if x>450 else 'right',color='#c03020',fontsize=7.5)
q.set_xlim(390,900); q.set_ylim(0,f[k].max()*1.22); q.set_xlabel('wavelength (nm)'); q.set_ylabel(r'flux ($10^{-18}$ W m$^{-2}$ nm$^{-1}$)'); q.legend(fontsize=6.3,loc='upper right',bbox_to_anchor=(1,.9)); q.set_title('(a) the star',fontsize=8)
q=ax[1]; name={r['name']:i for i,r in S.items()}; med=lambda c: sorted([t for t in T if t['class']==c and float(S[t['source_id']]['bp_rp'] or 9)<.9],key=lambda t: float(t['z_h_alpha'])); mid=lambda c: med(c)[len(med(c))//2]['source_id']; dq=max([t for t in T if t['class']=='DQ'],key=lambda t: -float(t['shape_cv_minus_dq']))['source_id']
Y=[(name['DW Cnc'],'DW Cnc, int. polar','#c03020'),(name['UU Col'],'UU Col, int. polar','#c03020'),(mid('polar'),None,'#2060a0'),(mid('DN'),None,'.35'),(STAR,'this star','k'),(name['V396 Hya'],'V396 Hya, helium binary','#b06010'),(dq,'white dwarf, DQ','#207040'),(mid('DA'),'white dwarf, DA','#207040')]
for j,(i,n,c) in enumerate(Y):
    g=F[i]/np.median(F[i][(W>560)&(W<640)]); off=1.5*(len(Y)-1-j); kk=(W>=430)&(W<=800); n=n or S[i]['name']+', '+{'polar':'polar','DN':'dwarf nova'}[S[i]['class']]; q.plot(W[kk],np.minimum(g[kk],3.2)+off,lw=1.2 if i==STAR else .8,color=c); q.text(812,g[(W>770)&(W<800)].mean()+off,n.replace(', ','\n'),fontsize=5.8,color=c,va='center',linespacing=.95)
for x in (486.1,656.3): q.axvline(x,color='#c03020',lw=.5,ls=':')
for x in (473.7,516.5,563.6): q.axvline(x,color='#207040',lw=.5,ls='--')
q.set_xlim(430,985); q.set_xticks([500,600,700,800]); q.set_yticks([]); q.set_ylim(0.2,1.5*7+3.1); q.set_xlabel('wavelength (nm)'); q.set_ylabel('flux, scaled and shifted'); q.set_title('(b) beside known stars',fontsize=8)
q=ax[2]; K=(('IP','int. polars'),('polar','polars'),('DN','dwarf novae'),('CV','CVs (SDSS)'),('unfitted DQ','DQ, no fit'),('AM CVn','helium bin.'),('DQ','DQ'),('DC','DC'),('DB','DB'),('DA','DA')); rng=np.random.default_rng(1)
for j,(c,n) in enumerate(K): z=np.array([float(t['z_h_alpha']) for t in T if t['class']==c]); q.plot(np.minimum(z,22),-j+rng.uniform(-.25,.25,len(z)),'o',ms=2,mec='none',alpha=.75,color='#c03020' if j<5 else '#b06010' if j==5 else '#207040')
z=[float(t['z_h_alpha']) for t in T if t['class']=='star'][0]; q.axvline(z,color='k',lw=.9); q.text(z+.4,.62,'this star',fontsize=6.5); q.axvline(5,color='.5',lw=.6,ls=':'); q.set_yticks([-j for j in range(len(K))]); q.set_yticklabels([n for _,n in K],fontsize=6.5); q.set_ylim(-9.6,1.1); q.set_xlim(-5,22.8); q.set_xlabel(r'strength of H$\alpha$ (scatters)'); q.set_title(r'(c) H$\alpha$ by kind',fontsize=8)
fg.savefig(P('tex','fig4.pdf'),bbox_inches='tight'); print('RESULT xp_figure',S[mid('polar')]['name'],S[mid('DN')]['name'],S[dq]['name'],S[mid('DA')]['name'])
