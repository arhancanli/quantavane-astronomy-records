"""From the published coefficients of the mean BP/RP spectra (Gaia DR4) to spectra in physical units. The instrument model is that of the official package GaiaXPy 3.0.0 (pip install gaiaxpy==3.0.0); the result is the same as that of its function calibrate(release='dr4'), which is tested here on the star itself.
usage: python xp_calibrate.py      reads data/xp_coefficients.csv and data/xp_star_mean_spectrum.csv, writes data/xp_spectra.csv, data/xp_spectra_short.csv (only the basis functions that Gaia calls useful for each star) and results/xp_star_errors.json"""
import os,csv,json,numpy as np,pandas as pd
from gaiaxpy import calibrate
from gaiaxpy.calibrator import calibrator as C
from gaiaxpy.core.config_dispatcher import CalibratorDispatcher
from gaiaxpy.input_reader import input_correction as IC
from gaiaxpy.core.generic_functions import array_to_symmetric_matrix
from xp_index import W,index,PLACES,STAR
H=os.path.dirname(os.path.abspath(__file__)); D=os.path.join(H,'..','data',''); csv.field_size_limit(10**9)
cf=CalibratorDispatcher().build(parsed_input_data=None,sampling=W,release='dr4',basis_type='basic'); m,w,_=getattr(C,'__generate_xp_matrices_and_merge')(W,cf,release='dr4'); M={b:np.asarray(m[b].get_design_matrix()) for b in ('bp','rp')}; fix=IC.prepare_corrections()
rows=list(csv.DictReader(open(D+'xp_coefficients.csv'))); use={r['source_id']:(int(float(r['bp_useful_bases'])),int(float(r['rp_useful_bases']))) for r in csv.DictReader(open(D+'xp_stars.csv'))}; out=[]; short=[]
for r in rows:
    f=g=0
    for b,n in zip(('bp','rp'),use[r['source_id']]): c=IC.correct_coefficients(np.array([float(x) for x in r[b+'_coefficients'].split()]),fix[b],b); f=f+w[b]*(c@M[b]); g=g+w[b]*(c[:n]@M[b][:n])
    out.append(f); short.append(g)
    if r['source_id']==STAR: mine=f
# the star with the official function, and the formal errors of its line indices from the full covariance
s,_=calibrate(D+'xp_star_mean_spectrum.csv',sampling=W,save_file=False,release='dr4',with_correlation=True,disable_info=True); a=np.asarray(s.flux.iloc[0],float); e=np.asarray(s.flux_error.iloc[0],float); R=array_to_symmetric_matrix(np.asarray(s[[c for c in s.columns if 'corr' in c.lower()][0]].iloc[0],float),len(W)); d=float(np.max(np.abs(a-mine))/a.max()); assert d<1e-6,d
V=R*np.outer(e,e); err={}
for n,p in PLACES.items():
    g=np.array([(index(a+h,*p)-index(a-h,*p))/2 for h in np.eye(len(W))*a.max()*1e-4])/(a.max()*1e-4); err[n]=float(np.sqrt(g@V@g))
json.dump(dict(formal_error_of_index=err,largest_difference_to_calibrate=d,flux_error=dict(zip([str(int(x)) for x in W],['%.3e'%x for x in e]))),open(os.path.join(H,'..','results','xp_star_errors.json'),'w'),indent=0)
for name,S in (('xp_spectra.csv',out),('xp_spectra_short.csv',short)):
    with open(D+name,'w') as f: f.write('source_id,'+','.join('f%d'%x for x in W)+'\n'); [f.write(r['source_id']+','+','.join('%.4e'%x for x in o)+'\n') for r,o in zip(rows,S)]
print('RESULT xp_calibrate %d spectra of %d rows'%(len(out),len(rows)),'difference to the official function %.1e'%d)
