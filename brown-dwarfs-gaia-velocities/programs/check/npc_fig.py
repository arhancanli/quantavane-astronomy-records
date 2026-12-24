import json,re,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from npc_vel import *
r=json.load(open('vel.json')); g={}
for l in open('mass.log'):
    m=re.match(r'Gaia velocities (.{13}) n (\d+) gain (\S+) f (\S+)\+-(\S+)',l)
    if m: g[m[1].strip()]=(float(m[3]),float(m[4]),float(m[5]))
fig,ax=plt.subplots(1,2,figsize=(12.5,5.6),gridspec_kw=dict(width_ratios=[1.25,1])); a=ax[0]
o=sorted(IDS,key=lambda s:r[s]['m10'][2]); lab=[]
for i,s in enumerate(o):
    x=r[s]; n=x['name']; y=len(o)-i; two=x['ng']<=2
    a.errorbar(x['f'],y+.13,xerr=x['sf'],fmt='o',mfc='w' if two else 'C3',color='C3',ms=6,label='APOGEE (open: only two epochs)' if i==0 else None)
    if g[n][2]<.45: a.errorbar(g[n][1],y-.13,xerr=g[n][2],fmt='s',color='C0',ms=4,label='Gaia epoch velocities' if i==0 or 'q' not in globals() else None); q=1
    if n.startswith('BD+29'): a.errorbar(1.03,y-.33,xerr=.06,fmt='D',color='k',ms=5,label='APOGEE + SOPHIE + ELODIE')
    lab.append(f"{n}  {x['m10'][2]:.0f} MJ, {x['ng']} epochs")
a.axvline(1,color='k',lw=1); a.axvline(0,color='.6',ls='--'); a.axvspan(.4,.7,color='C1',alpha=.18,label='twin of similar stars (simple model)'); a.set_yticks(range(len(o),0,-1),lab,fontsize=8.5); a.set_xlabel('measured motion / motion predicted for a dark companion'); a.legend(fontsize=7.5,loc='lower left'); a.set_xlim(-.75,1.8)
s='1464103812327049984'; el={(q_['source_id'],q_['solution_type']):q_ for f in('main','supp') for q_ in csv.DictReader(open(D+f'el_{f}.csv')) if q_['source_id']==s}; mu,L,_=orbit(el[(s,r[s]['st'])]); jd=np.array(r[s]['jd']); v=np.array(r[s]['v']); sg=np.array(r[s]['sg']); rng=np.random.default_rng(1); ch,be=ens(r[s]['sign'],0,mu,L,jd,v,sg,rng,ns=800); p=(mu+ch@L.T)[::40]; T=np.linspace(2452200,2459300,900); m=r[s]['sign']*vel(p,T); w=1/sg**2; gg=((v-r[s]['sign']*vel(p,jd))@w)/w.sum(); C=m+gg[:,None]; lo,md,hi=np.percentile(C,[16,50,84],axis=0); b=ax[1]; b.fill_between(T-2450000,lo,hi,color='C0',alpha=.35,label='Gaia orbit, phase settled by APOGEE'); b.plot(T-2450000,md,color='C0',lw=1); b.errorbar(jd-2450000,v,yerr=sg,fmt='o',color='C3',ms=4,label='APOGEE')
h=[l.split('\t') for l in open('soph.tsv').read().splitlines()[3:]]; t=np.array([float(x[3])-50000 for x in h]); y=np.array([float(x[4]) for x in h]); e=np.array([x[2].strip()=='E' for x in h]); b.plot(t[~e],y[~e]+.274,'kD',ms=4,label='SOPHIE, shifted by +0.27 km/s'); b.plot(t[e],y[e]+.274,'k^',ms=6,label='ELODIE 2002, same shift'); b.set_xlabel('Julian day - 2450000'); b.set_ylabel('velocity, km/s'); b.set_title('BD+29 2346: velocities older than Gaia follow the orbit',fontsize=10); b.legend(fontsize=7.5); fig.tight_layout(); fig.savefig('forest.png',dpi=120); print('RESULT fig')
