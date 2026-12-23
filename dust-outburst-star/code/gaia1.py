import sys,json; sys.path.insert(0,'../../common')
from tapr import q
S=6055847232492977408
t=q(f"select * from gaiadr4.gaia_source where source_id={S}",tries=4,to=60); open('data/src.csv','w').write(t); print(len(t),t[:150])
t=q("select source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,ruwe,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,radial_velocity,phot_variable_flag from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',197.16992,-60.49585,0.0334))",n=5000,tries=4,to=60); open('data/near2am.csv','w').write(t); print(t.count('\n'),t[:200])
t=q(f"select * from gaiadr4.astrophysical_parameters where source_id={S}",tries=3,to=60); open('data/ap.csv','w').write(t); print(len(t),t[:150])
