# figures.py: the two figures of the paper, from logs/ and data/ only
import re,os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from correction import *; from share_common import rows,g_all,FIGS
plt.rcParams.update({'font.size':9,'font.family':'serif'})
cor=open(os.path.join(LOGS,'correction.log')).read(); one=open(os.path.join(LOGS,'first_fit.log')).read()
C=lambda lab:[float(x) for x in re.search(r'RESULT %s corrected \| ([\d.]+) \(([\d.]+) to ([\d.]+)'%lab,cor).groups()]
P=lambda mode,tag:[float(x) for x in re.search(r'RESULT %s \| %s[^|]*\| n \d+ \| share ([\d.]+) \(([\d.]+) to ([\d.]+)\)'%(mode,tag),one).groups()]
L=[('Connor et al. 2025, 69 bursts',(.91,.86,.96),'k','s'),(None,)*4,
 ('68 bursts, everything free, corrected',C('68 bursts'),'C3','o'),('strict list of 60, corrected',C('strict 60'),'C3','o'),(None,)*4,
 ('68 bursts, as fitted',fitted('main'),'C0','o'),('  second program',P('free','the 68'),'C0','o'),('  gas scatter of one simulation',fitted('simfree'),'C0','o'),('  formulas as printed, halo 30',P('printed','the 68'),'C0','o'),('  partition-free estimate',P('direct','the 68'),'C0','o'),
 ('strict list of 60, as fitted',fitted('strict'),'C0','o'),('  redshift above 0.2 (%d)'%fitted('far')[-1],fitted('far'),'C0','o'),('  redshift below 0.2 (%d)'%fitted('near')[-1],fitted('near'),'C0','o'),('  without MeerKAT (%d)'%fitted('nomeerkat')[-1],fitted('nomeerkat'),'C0','o'),(None,)*4,
 ('59 bursts of the 2025 fit, as fitted',fitted('old'),'0.4','o')]
fig,a=plt.subplots(figsize=(6.6,4.3)); n=len(L); tk=[];tl=[]
for i,(l,v,c,m) in enumerate(L):
    if l is None: continue
    y=n-i; a.errorbar(v[0],y,xerr=[[v[0]-v[1]],[v[2]-v[0]]],fmt=m,color=c,ms=4.5,capsize=2.5,lw=1.2); tk.append(y); tl.append(l)
a.axvspan(1,1.6,color='0.92'); a.text(1.02,n+.75,'not possible',fontsize=7.5,color='0.35'); a.axvline(.7,color='C3',ls=':'); a.text(.705,n+.75,'0.70',fontsize=7.5,color='C3'); a.axvline(.91,color='k',ls='--',lw=.7)
a.set_yticks(tk); a.set_yticklabels(tl); a.set_xlim(.3,1.45); a.set_ylim(.2,n+1.6); a.set_xlabel('share of the ordinary matter that is diffuse gas (68% ranges)'); plt.tight_layout(); plt.savefig(os.path.join(FIGS,'fig1_share.pdf')); plt.savefig(os.path.join(FIGS,'fig1_share.png'),dpi=140); plt.close()
fig,ax=plt.subplots(1,2,figsize=(7.2,3.1),gridspec_kw={'width_ratios':[1.15,1]}); a=ax[0]; z=np.linspace(.005,1.4,60); G=np.array([g_all(x) for x in z])
for t,c in (('CHIME','C0'),('ASKAP','C1'),('DSA','C2'),('MeerKAT','C4')):
    R=rows(lambda r:r['used']=='1' and r['telescope']==t); a.plot([float(r['redshift']) for r in R],[float(r['dispersion'])-float(r['disc_ne2001'])-30 for r in R],'o',ms=3.5,color=c,label='%s (%d)'%(t,len(R)))
R=rows(lambda r:r['reason_if_not_used'].startswith('behind the Andromeda')); a.plot([float(r['redshift']) for r in R],[float(r['dispersion'])-float(r['disc_ne2001'])-30 for r in R],'x',ms=5,color='0.4',label='behind Andromeda (left out)')
a.plot(z,G,'k-',lw=1,label='mean, share 1.0, no host part'); a.plot(z,.7*G,'k:',lw=1,label='mean, share 0.70'); a.set_xlabel('redshift of the host galaxy'); a.set_ylabel('dispersion beyond the\nMilky Way (pc cm$^{-3}$)'); a.legend(fontsize=6.0,loc='lower right',borderpad=.3,labelspacing=.3); a.set_xlim(0,1.4); a.set_ylim(0,1650)
b=ax[1]; T,M,q,s,S=ladder(['full_70','full_80','full_90','full_100','full_110']); X=fitted('main')[0]; b.axhspan(X-.002,X+.002,color='C3'); b.text(.655,X+.015,'the 68 bursts',color='C3',fontsize=7.5)
for t,v in zip(T,S): b.plot(t+np.random.default_rng(1).uniform(-.02,.02,len(v)),v,'.',ms=1.6,color='0.65'); b.errorbar(t,np.median(v),yerr=[[np.median(v)-np.percentile(v,5)],[np.percentile(v,95)-np.median(v)]],fmt='o',color='C0',ms=4,capsize=3)
b.plot([.65,1.15],[.65,1.15],'k--',lw=.7); b.plot([.65,1.15],[q+s*.65,q+s*1.15],'C0-',lw=.8); b.set_xlabel('true share of the artificial sample'); b.set_ylabel('fitted share'); b.set_xlim(.65,1.15); b.set_ylim(.55,1.5); plt.tight_layout(); plt.savefig(os.path.join(FIGS,'fig2_bursts.pdf')); plt.savefig(os.path.join(FIGS,'fig2_bursts.png'),dpi=140); print('RESULT figures done')
