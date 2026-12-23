"""Common offset left after the DR4 parallax correction, from giants of the Magellanic Clouds (G 13 to 17.2, colours of cluster giants).  python code/clouds.py [FOLDER] -> logs/clouds.log, data/clouds.csv"""
from tips_lib import *
import sys,pandas as pd
IN=os.path.join(sys.argv[1] if len(sys.argv)>1 else DATA+'gaia',''); out=open(LOGS+'clouds.log','w'); T=[]; A=[]
def say(*a): s=' '.join(map(str,a)); print(s); out.write(s+'\n')
def mean(x,e,fl=15.):
    s=np.sqrt(e*e+fl*fl); w=1/s**2; m=np.median(x)
    for _ in range(5): k=abs(x-m)<4*s; m=(w*x)[k].sum()/w[k].sum()
    return m,np.sqrt((w*w*e*e)[k].sum())/w[k].sum(),int(k.sum())
P0=dict(lmc=1e3/49.59,smc=1e3/62.44); say('expected parallax: LMC %.2f (49.59 kpc, Pietrzynski et al. 2019), SMC %.2f (62.44 kpc, Graczyk et al. 2020) microarcsec'%(P0['lmc'],P0['smc']))
for g,p0 in P0.items():
    F=[]
    for k in range(8):
        d=pd.read_csv(IN+f'{g}_{k}.csv'); d=d[(d.astrometry_origin.astype(str).str.strip('"')=='all_source_astrometry')&d.parallax.notna()&d.tentative_parallax_bias.notna()&d.nu_eff_used_in_astrometry.notna()].copy()
        d['x']=1e3*(d.parallax-d.tentative_parallax_bias); d['e']=1.1e3*d.parallax_error; d=d[(d.astrometric_gof_al<3)&(d.ipd_frac_multi_peak<=2)&(d.visibility_periods_used>=12)&(d.bp_rp>.9)&(abs(d.x)<5*d.e+60)]; x,y=d.pmra.median(),d.pmdec.median()
        for _ in range(10): q=np.hypot(d.pmra-x,d.pmdec-y); kk=q<np.sqrt(.12**2+2*d.pmra_error**2+2*d.pmdec_error**2)*1.6; x,y=d.pmra[kk].median(),d.pmdec[kk].median()
        d=d[kk].copy(); d['x']-=p0; d['g']=g; a=mean(d.x.values,d.e.values); F.append(a[0]); T.append((g,k,round(d.ra.mean(),2),round(d.dec.mean(),2),a[2],round(a[0],2),round(a[1],2))); A.append(d)
    F=np.array(F); say(f'{g}: {sum(t[4] for t in T if t[0]==g)} giants, 8 fields, corrected minus expected {F.mean():+.2f}, scatter of the fields {F.std(ddof=1):.2f}, error of the mean {F.std(ddof=1)/8**.5:.2f}')
D=pd.concat(A)
for t,v,ed,z in(('G','phot_g_mean_mag',(13,15,16,17.2),D),('effective wavenumber','nu_eff_used_in_astrometry',(1.2,1.3,1.35,1.4,1.45,1.5,1.6),D)):
    for g in('lmc','smc','both'):
        s=z if g=='both' else z[z.g==g]; o=[]
        for a,b in zip(ed[:-1],ed[1:]):
            k=(s[v]>=a)&(s[v]<b)
            if k.sum()>100: m=mean(s.x[k].values,s.e[k].values); o.append(f'{a}-{b}: {m[0]:+.1f}+-{m[1]:.1f} ({m[2]})')
        say(f'   {g} by {t}: '+'; '.join(o))
s=D[D.visibility_periods_used>42]; say('   only more than 42 visibility periods: '+'; '.join(f'{g} {np.mean([mean(s.x[(s.g==g)&k_].values,s.e[(s.g==g)&k_].values)[0] for k_ in [np.ones(len(s),bool)]]):+.2f} ({(s.g==g).sum()})' for g in P0))
with open(DATA+'clouds.csv','w',newline='') as f: w=csv.writer(f); w.writerow('galaxy,field,ra,dec,giants,offset_uas,e_offset_uas'.split(',')); w.writerows(T)
