import sys,os,time; sys.path.insert(0,'../../common'); from tapr import q
C="""o.source_id,g.ra,g.dec,g.phot_g_mean_mag as g,g.bp_rp,g.parallax,g.ruwe,o.solution_type,o.subtype,o.period,o.period_error,o.eccentricity as e,o.eccentricity_error as e_e,o.t_periastron as tp,o.t_periastron_error as tp_e,o.arg_periastron as w,o.arg_periastron_error as w_e,o.semi_amplitude_primary as k1,o.semi_amplitude_primary_error as k1_e,o.semi_amplitude_secondary as k2,o.significance,o.gof,o.conf_spectro_period,o.inclination,o.rv_n_good_obs_primary as nrv,g.teff,g.logg,x.radius_flame,x.mass_flame,x.radius_gspphot,x.teff_gspphot"""
fn='data/dr4_targets.csv'; out=[]; hdr=None
for lo,hi in ((1,3),(3,6),(6,10),(10,16),(16,25),(25,40)):
    s=f"select {C} from gaiadr4.nss_two_body_orbit as o join gaiadr4.gaia_source as g on g.source_id=o.source_id left join gaiadr4.ap_xp as x on x.source_id=o.source_id where o.solution_type in ('SB1','SB2','AstroSpectroSB1','AstroSpectroSB2','SB2ScanAngleK1') and o.eccentricity>0.25 and o.period>={lo} and o.period<{hi} and g.phot_g_mean_mag<12.5"
    t0=time.time(); r=q(s,50000,3,240); L=r.splitlines()
    if r.startswith('ERR'): print(lo,hi,r[-500:]); sys.exit()
    hdr=L[0]; out+=L[1:]; print(lo,hi,len(L)-1,round(time.time()-t0),flush=True)
open(fn,'w').write('\n'.join([hdr]+out)+'\n'); print(hdr); print(out[0]); print(len(out))
