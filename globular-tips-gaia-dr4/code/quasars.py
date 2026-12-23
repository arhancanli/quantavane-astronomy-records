"""Corrected DR4 parallaxes of quasars around the clusters.  python code/quasars.py [FOLDER] -> logs/quasars.log, data/quasars.csv"""
from tips_lib import *
import sys
IN=os.path.join(sys.argv[1] if len(sys.argv)>1 else DATA+'gaia',''); out=open(LOGS+'quasars.log','w'); Q={}; T=[]
def say(*a): s=' '.join(map(str,a)); print(s); out.write(s+'\n')
def mean(a): w=1/(1.05*a[:,1])**2; s=abs(a[:,0])<5*a[:,1]+50; return float((a[s,0]*w[s]).sum()/w[s].sum()),float(w[s].sum()**-.5),int(s.sum())
for n in C:
    if not os.path.exists(IN+f'qso_{n}.csv'): continue
    v={r['source_id']:(1e3*(float(r['parallax'])-float(r['tentative_parallax_bias'])),1e3*float(r['parallax_error']),float(r['phot_g_mean_mag']),1e3*float(r['tentative_parallax_bias'])) for r in csv.DictReader(open(IN+f'qso_{n}.csv')) if r['parallax'] not in('','null') and r['tentative_parallax_bias'] not in('','null') and r['astrometry_origin'].strip('"')=='all_source_astrometry'}; Q.update(v)
    if len(v)>30: T.append((n,*[round(x,2) for x in mean(np.array(list(v.values())))]))
a=np.array(list(Q.values())); m=mean(a); say(f'{len(T)} fields, {m[2]} quasars with G < 20: corrected {m[0]:+.1f} +- {m[1]:.1f} microarcsec; median bias before the correction {np.median(a[:,3]):.1f}')
for lo,hi in((0,18),(0,18.5),(18.5,19),(19,20)): k=(a[:,2]>=lo)&(a[:,2]<hi); m=mean(a[k]); say(f'   G {lo}-{hi}: {m[0]:+.1f} +- {m[1]:.1f} ({m[2]})')
q=np.array([t[1:3] for t in T]); G=np.arange(0,20.01,.05); mu=(q[:,0]/q[:,1]**2).sum()/(1/q[:,1]**2).sum(); L=[(np.log(q[:,1]**2+g*g)+(q[:,0]-mu)**2/(q[:,1]**2+g*g)).sum() for g in G]; say(f'   scatter from field to field beyond the errors {G[int(np.argmin(L))]:.1f} (typical error of a field {np.median(q[:,1]):.1f})')
with open(DATA+'quasars.csv','w',newline='') as f: w=csv.writer(f); w.writerow('field_of_ngc,offset_uas,e_offset_uas,quasars'.split(',')); w.writerows(T)
