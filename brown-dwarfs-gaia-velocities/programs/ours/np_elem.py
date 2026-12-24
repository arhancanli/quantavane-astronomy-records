# full elements + covariance + quality columns for the matched stars (Gaia TAP, batches of 150 stars)
import sys,json,csv,io,os; sys.path.insert(0,'PATH_TO_TAP_HELPER')
from tapr import q
ids=sorted({o['sid'] for o in json.load(open('data/xap.json'))}); print(len(ids))
def run(name,sel):
    out=[]; hdr=None
    for i in range(0,len(ids),150):
        b=','.join(ids[i:i+150]); r=q(sel.replace('@',b),5000,4,120)
        if r[:3]=='ERR': print(name,i,r[:300]); return
        l=list(csv.reader(io.StringIO(r))); hdr=l[0]; out+=l[1:]
    with open(f'data/{name}.csv','w') as f: w=csv.writer(f); w.writerow(hdr); w.writerows(out)
    print(name,len(out),len({r[hdr.index('source_id')] for r in out}),flush=True)
run('el_main',"select * from gaiadr4.nss_two_body_orbit where source_id in (@)")
run('el_supp',"select * from gaiadr4.nss_two_body_orbit_supp where source_id in (@)")
run('el_mass',"select * from gaiadr4.nss_masses where source_id in (@)")
run('el_multi',"select * from gaiadr4.nss_multiple_orbits where source_id in (@)")
run('el_src',"select source_id,phot_g_mean_mag,bp_rp,parallax,parallax_error,ruwe,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,vbroad,vbroad_error,radial_velocity,radial_velocity_error,ra,dec,pmra,pmdec from gaiadr4.gaia_source where source_id in (@)")
run('el_rvs',"select source_id,rv_amplitude_robust,rv_chisq_pvalue,rv_nb_transits,rv_invalid_reason,rv_assumed_sb2,fraction_double_lined,rv_mean_of_errors_robust,rv_std_dev_robust,radial_velocity_single_is_valid from gaiadr4.all_source_rvs where source_id in (@)")
print('RESULT elem done')
