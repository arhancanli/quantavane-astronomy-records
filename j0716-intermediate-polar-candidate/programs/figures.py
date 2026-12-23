"""Makes the three figures of the paper from data/, tables/ and results/. usage: python figures.py"""
import json,csv,os,sys,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import b_tools as A
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as pl
pl.rcParams.update({'font.family':'serif','font.size':8,'axes.linewidth':.6,'mathtext.fontset':'stix','xtick.direction':'in','ytick.direction':'in','legend.frameon':False,'pdf.fonttype':42}); J=lambda n: json.load(open(os.path.join(H,'..','results',n+'.json'))); X=os.path.join(H,'..','tex',''); os.makedirs(X,exist_ok=True)
B,a,PH=J('b_clock'),J('a_clock'),J('phase_other'); f0,T0=30.063216,3618.94788; YR={7:'Jan 2019',33:'Jan 2021',34:'Jan 2021',61:'Jan 2023',87:'Dec 2024',88:'Jan 2025',109:'Oct 2026',110:'Nov 2026'}
from astropy.time import Time
S=[7,33,34,61,87,88,109,110]; L=A.curves(); names=['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec']
for s in S: d=Time(2457000+L[s]['t'].mean(),format='jd').ymdhms; YR[s]='%s %d'%(names[int(d['month'])-1],d['year'])
def fold(t,y,w,f,nb): b=(((t-T0)*f)%1*nb).astype(int); n=np.bincount(b,w,nb); m=np.bincount(b,y*w,nb)/n; e=np.sqrt(np.bincount(b,w*(y-m[b])**2,nb)/n/np.maximum(np.bincount(b,minlength=nb),1)); return m,e
# figure 1: the clock in every sector, two programs, and in other telescopes
fg,ax=pl.subplots(1,3,figsize=(7.1,3.45),gridspec_kw=dict(width_ratios=[1.15,.9,1.05],wspace=.36)); q=ax[0]
for i,s in enumerate(S):
    nb=12 if s==7 else 20; off=-8.5*i; x=(np.arange(2*nb)+.5)/nb; m,e=fold(L[s]['t'],L[s]['r'],L[s]['w']**2,f0,nb); q.errorbar(x,np.tile(m,2)+off,np.tile(e,2),fmt='o',ms=2,lw=.6,color='k'); xx=np.linspace(0,2,200); v=B['sector'][str(s)]; ph=((v['tmax']-2457000-T0)*f0)%1; k=np.sinc(f0*L[s]['dt']); q.plot(xx,off+v['amp']*k*np.cos(2*np.pi*(xx-ph)),'-',lw=.7,color='#c03020'); q.text(2.04,off,'S%d\n%s'%(s,YR[s]),fontsize=6.3,va='center')
q.set_xlim(0,2); q.set_ylim(-8.5*7-6,6); q.set_xlabel('phase of the 47.90 min clock'); q.set_ylabel('TESS light, electrons per second (shifted)'); q.set_title('(a) eight sectors, one clock',fontsize=8)
q=ax[1]; y=-8.5*np.arange(8)
q.errorbar([B['sector'][str(s)]['omc_s'] for s in S],y+.9,xerr=[B['sector'][str(s)]['e_tmax_s'] for s in S],fmt='o',ms=3,color='k',lw=.8,label='program B'); q.errorbar([a[str(s)]['omc_s'] for s in S],y-.9,xerr=[a[str(s)]['e_omc_s'] for s in S],fmt='s',ms=2.8,color='#c03020',lw=.8,label='program A')
q.axvline(0,color='.6',lw=.6); q.set_yticks([]); q.set_ylim(-8.5*7-6,6); q.set_xlabel('maximum early or late (s)'); q.set_title('(b) against one steady period',fontsize=8); q.set_xlim(-95,60); q.legend(fontsize=6.3,loc='lower left',handletextpad=.1,borderpad=.1)
q=ax[2]; G=[r for r in csv.DictReader(open(A.D+'gaia_epochs.csv')) if r['band']=='G']; t=np.array([float(r['bjd_tdb']) for r in G]); m=np.array([float(r['mag']) for r in G]); g=np.cumsum(np.r_[0,np.diff(t)>1.5]); k=np.array([(g==v).sum()>1 for v in g]); fl=10**(-.4*(m-np.median(m))); t,g,fl=t[k],g[k],fl[k]; Gm=np.column_stack([(g==v)*1. for v in np.unique(g)]); Bm=np.column_stack([Gm,np.cos(2*np.pi*f0*(t-T0-2457000)),np.sin(2*np.pi*f0*(t-T0-2457000))]); c=np.linalg.lstsq(Bm,fl,rcond=None)[0]; r=fl-Gm@c[:-2]; p=((t-T0-2457000)*f0)%1; xx=np.linspace(0,2,200)
for z in (0,1): q.plot(p+z,r,'o',ms=2.2,color='#2060a0',mec='none',alpha=.8)
q.plot(xx,c[-2]*np.cos(2*np.pi*xx)+c[-1]*np.sin(2*np.pi*xx),'-',lw=.9,color='#2060a0'); q.text(.05,.62,'Gaia G, 2014-2020',color='#2060a0',fontsize=7)
R=list(csv.DictReader(open(A.D+'ground_epochs.csv'))); t=np.array([float(x['bjd_tdb']) for x in R]); b=np.array([x['survey']+x['band'] for x in R]); m=np.array([float(x['mag']) for x in R]); e=np.hypot([max(.02 if x['survey']=='DECam' else .03,float(x['e_mag'])) for x in R],.06); n=np.floor(t-1); k=np.array([(n==v).sum()>1 for v in n]); t,b,m,e,n=t[k],b[k],m[k],e[k],n[k]; Gm=np.column_stack([(n==v)*1. for v in np.unique(n)]+[(b==v)*1. for v in np.unique(b)[1:]]); Bm=np.column_stack([Gm,np.cos(2*np.pi*f0*(t-T0-2457000)),np.sin(2*np.pi*f0*(t-T0-2457000))])/e[:,None]; c=np.linalg.lstsq(Bm,m/e,rcond=None)[0]; r=-(m-Gm@c[:-2]); p=((t-T0-2457000)*f0)%1; d=np.array([v[0]=='D' for v in b])
for z in (0,1): q.plot(p[d]+z,r[d]-1.0,'o',ms=2.2,color='#207040',mec='none',alpha=.8); q.plot(p[~d]+z,r[~d]-1.0,'^',ms=2.4,color='#b06010',mec='none',alpha=.8)
q.plot(xx,-1.0-(c[-2]*np.cos(2*np.pi*xx)+c[-1]*np.sin(2*np.pi*xx)),'-',lw=.9,color='#207040'); q.text(.05,-.56,'DECam (dots), SkyMapper\n(triangles), 2013-2021',fontsize=6.6,color='#207040'); q.set_ylim(-1.75,.8); q.set_xlim(0,2); q.set_yticks([-1.2,-1,-.8,-.2,0,.2]); q.set_yticklabels(['-0.2','0','0.2','-0.2','0','0.2']); q.set_xlabel('phase predicted by TESS'); q.set_ylabel('light about the mean of the visit',labelpad=1); q.set_title('(c) other telescopes',fontsize=8)
fg.savefig(X+'fig1.pdf',bbox_inches='tight'); pl.close(fg)
# figure 2: the short aliases, the rest spectrum
fg,ax=pl.subplots(1,2,figsize=(7.1,2.1),gridspec_kw=dict(width_ratios=[1,1.75],wspace=.2)); q=ax[0]
for n,c,m,l in (('true','k','o','47.90 min'),('215','#c03020','s','215 s'),('187','#2060a0','^','187 s')): v=B['alias'][n]; q.errorbar(np.arange(8)+{'true':0,'215':-.12,'187':.12}[n],np.array(v['f'])-v['mean'],v['e'],fmt=m,ms=3,lw=.7,color=c,label=l)
q.set_xticks(range(8)); q.set_xticklabels(S); q.set_xlabel('TESS sector'); q.set_ylabel('frequency minus mean (per day)'); q.axhline(0,color='.6',lw=.5); q.legend(fontsize=6.5,loc='lower center',ncol=3,handletextpad=.1,columnspacing=.8); q.set_ylim(-.0215,.0165); q.set_title('(a) a true period must not move',fontsize=8)
q=ax[1]; z=np.load(os.path.join(H,'..','results','b_rest_spectrum.npz')); f,p=z['f'],z['power']; k=(f>5)&(f<95); q.plot(f[k],p[k],lw=.5,color='k'); q.axhline(B['shuffle72'],color='.5',ls=':',lw=.7); w,o=30.0632,B['lines']['second'][0]
for x,n,dy in ((o,'$f_2$',4),(w-o,'$f_1-f_2$',4),(2*o,'$2f_2$',4),(2*(w-o),'$2(f_1-f_2)$',4),(w+o,'$f_1+f_2$',16),(3*w,'$3f_1$',4)): j=(f>x-.1)&(f<x+.1); q.text(x,p[j].max()+dy,n,ha='center',fontsize=7,color='#c03020')
for x in (w,2*w): q.axvline(x,color='#2060a0',lw=.5,ls='--')
q.text(w+.6,285,'$f_1$ (taken out)',fontsize=6.5,color='#2060a0'); q.text(2*w+.6,285,'$2f_1$ (taken out)',fontsize=6.5,color='#2060a0'); q.set_xlim(5,95); q.set_ylim(0,330); q.set_xlabel('cycles per day'); q.set_ylabel('power, sum of seven sectors'); q.set_title('(b) what is left after the 47.90 min clock is taken out',fontsize=8)
fg.savefig(X+'fig2.pdf',bbox_inches='tight'); pl.close(fg)
# figure 3: beside known accretors
P=list(csv.DictReader(open(os.path.join(H,'..','tables','known_accretors.csv')))); num=lambda r,k: float(r[k]) if r[k] else np.nan; me=[r for r in P if r['name']=='J0716-3728'][0]; C=(('DN','.65','.',3,'dwarf novae'),('polar','#2060a0','s',2.6,'polars'),('IP','#c03020','o',3.2,'intermediate polars')); fg,ax=pl.subplots(1,3,figsize=(7.1,2.2),gridspec_kw=dict(wspace=.36)); q=ax[0]
for c,col,m,ms,l in C: R=[r for r in P if r['class']==c]; q.plot([num(r,'bp_rp') for r in R],[num(r,'abs_mag_g') for r in R],m,ms=ms,color=col,mec='none',label=l)
q.plot(num(me,'bp_rp'),num(me,'abs_mag_g'),'*',ms=11,color='k',mec='w',mew=.5); q.set_xlim(-.6,2.3); q.set_ylim(14,0.6); q.set_xlabel('BP $-$ RP'); q.set_ylabel('absolute magnitude in G'); q.legend(fontsize=6,loc='upper right',handletextpad=0,labelspacing=.25,borderpad=.2); q.set_title('(a) colour and brightness',fontsize=8); q=ax[1]
for c,col,m,ms,l in C: R=[r for r in P if r['class']==c]; q.plot([num(r,'log_fx_fo') for r in R],[num(r,'hardness') for r in R],m,ms=ms,color=col,mec='none')
q.plot(num(me,'log_fx_fo'),num(me,'hardness'),'*',ms=11,color='k',mec='w',mew=.5); q.set_xlim(-2.6,1.9); q.set_ylim(-1.05,1.1); q.set_xlabel('log (X-rays / visible light)'); q.set_ylabel('X-ray hardness',labelpad=0); q.set_title('(b) X-rays',fontsize=8); q=ax[2]
R=[r for r in P if r['class']=='IP' and r['spin_min'] and r['orbit_min'] and r['name'] not in ('J0503-2823',)]; q.loglog([num(r,'orbit_min') for r in R],[num(r,'spin_min') for r in R],'o',ms=3.2,color='#c03020',mec='none'); x=np.array([50,2000]); q.plot(x,x,'-',lw=.6,color='.6'); q.plot(x,.1*x,':',lw=.6,color='.6'); q.text(170,205,'equal',fontsize=6,color='.4',rotation=30); q.text(560,33,'one tenth',fontsize=6,color='.4',rotation=30)
RD=dict(B['readings'],E=(2*1440/(30.0632+B['lines']['second'][0]),1440/B['lines']['second'][0]))
for n,(s,o) in RD.items(): q.plot(o,s,'*',ms=8,color='k',mec='w',mew=.4); q.annotate(n,(o,s),xytext=((-9,-3) if n=='B' else (5,-2.5)),textcoords='offset points',fontsize=7)
q.set_xlim(55,1200); q.set_ylim(.4,400); q.set_xlabel('orbit (minutes)'); q.set_ylabel('spin (minutes)',labelpad=0); q.set_title('(c) spin and orbit',fontsize=8); fg.savefig(X+'fig3.pdf',bbox_inches='tight')
print('RESULT figures',[os.path.getsize(X+'fig%d.pdf'%i) for i in (1,2,3)],YR)
