# UBC 231 at the declination of Cantat-Gaudin 2020 (change 1, rule 1). The two files of the wrong field go to data/old. usage: fetch4.py 4 | 3
import os,sys,re,math; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fetch2 import q,tsv,D
r=dict(next(t for t in tsv('cra_table2-4.tsv') if t['Cluster']=='UBC 231')); r['RAJ2000'],r['DEJ2000']='115.551','-26.305'
os.makedirs(D+'old',exist_ok=True); dr=sys.argv[1]; f=f'cl{dr}_UBC_231.csv'
if os.path.exists(D+'g/'+f) and not os.path.exists(D+'old/'+f): os.rename(D+'g/'+f,D+'old/'+f)
if dr=='3':
    from fetch3 import cone
    cone(r,f)
else:
    G4='g.source_id,g.ra,g.dec,g.astrometric_params,g.parallax,g.parallax_error,g.pmra,g.pmdec,g.pmra_error,g.pmdec_error,g.tentative_parallax_bias as z,g.nu_eff_used_in_astrometry as nueff,g.pseudocolour,g.unreliable_astrometry as unrel,g.astrometric_gof_al as gof,g.ruwe,g.phot_g_mean_mag as gmag,g.bp_rp,g.astrometry_origin'
    px=float(r['plxCl'])/1000; R=min(.6,math.degrees(10*px/1000)); a,d,pa,pd=(float(r[k]) for k in('RAJ2000','DEJ2000','pmRACl','pmDECl'))
    print(len(q(f'select {G4} from gaiadr4.gaia_source g where 1=contains(point(g.ra,g.dec),circle({a},{d},{R:.4f})) and g.pmra between {pa-1} and {pa+1} and g.pmdec between {pd-1} and {pd+1} and g.phot_g_mean_mag<17.5',f)),'stars')
print('RESULT fetch4',dr)
