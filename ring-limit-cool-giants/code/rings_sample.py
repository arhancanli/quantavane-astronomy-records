"""Sample tables. cool: P>15 d, R 0.5-2.5 RJ, transiting, confirmed; hot control: P<5 d, R>0.8 RJ, Tmag<10.3 (no ring can live there). Union of PS copy and exoplanet.eu. -> data/sample.csv"""
import pandas as pd,numpy as np,hashlib
RJ=11.209
e=pd.read_csv('data/catalogue_rows.csv',low_memory=False); e=e[e.planet_status=='Confirmed'].reset_index(drop=True)
q=pd.read_csv('data/ps.csv')
q=q[(q.tran_flag==1)&(q.pl_orbper.notna())].reset_index(drop=True); q['R']=q.pl_rade/RJ
cb=('kepler-16','kepler-34','kepler-35','kepler-47','kepler-453','kepler-1647','toi-1338','tic 172900988','kepler-38','kepler-64','kepler-413','kepler-1661','kic 5437945')
def m(r,E=e):
    d=np.hypot((E.ra-r.ra)*np.cos(np.radians(r.dec)),E.dec-r.dec)*3600; k=E.index[(d<15)&(abs(E.orbital_period/r.pl_orbper-1)<.02)]
    return k[0] if len(k) else -1
C=q[((q.pl_orbper>15)&(q.R>.5)&(q.R<2.5))|((q.pl_orbper<5)&(q.R>.8)&(q.sy_tmag<10.3))].copy()
C['eu']=[m(r) for r in C.itertuples()]
used=set(C.eu)
ex=e[(e.orbital_period>15)&(e.radius>.5)&(e.radius<2.5)&e.detection_type.astype(str).str.contains('Transit')&~e.index.isin(used)]
X=[]
for i,r in ex.iterrows():
    d=np.hypot((q.ra-r.ra)*np.cos(np.radians(r.dec)),q.dec-r.dec)*3600; j=d.idxmin(); same=d[j]<15
    pj=q.index[(d<15)&(abs(q.pl_orbper/r.orbital_period-1)<.02)]
    if len(pj): continue      # in PS with a radius outside the cut or in C already
    X.append(dict(pl_name=r['name'],hostname=r.star_name,tic_id=q.tic_id[j] if same else None,gaia_dr3_id=q.gaia_dr3_id[j] if same else None,ra=r.ra,dec=r.dec,sy_tmag=q.sy_tmag[j] if same else np.nan,pl_orbper=r.orbital_period,pl_tranmid=r.tzero_tr,pl_trandep=np.nan,pl_trandur=np.nan,R=r.radius,st_rad=r.star_radius,st_teff=r.star_teff,disc_facility='EU',eu=i))
C=pd.concat([C,pd.DataFrame(X)],ignore_index=True)
for a,b in [('mass','mass'),('mass_lo','mass_error_min'),('mass_hi','mass_error_max'),('eR','radius'),('eR_lo','radius_error_min'),('eR_hi','radius_error_max'),('ecc','eccentricity'),('ecc_lo','eccentricity_error_min'),('ecc_hi','eccentricity_error_max'),('om','omega'),('om_e','omega_error_max'),('b','impact_parameter'),('sm','star_mass'),('sr','star_radius'),('steff','star_teff'),('age','star_age'),('a','semi_major_axis'),('t0eu','tzero_tr'),('inc','inclination'),('magv','mag_v')]:
    C[a]=[e.at[i,b] if i>=0 else np.nan for i in C.eu]
C=C[~C.hostname.str.lower().str.startswith(cb)]; C['kind']=np.where(C.pl_orbper>15,'cool','hot')
C['id']=['r'+hashlib.sha256((str(n)+'rings23dec').encode()).hexdigest()[:6] for n in C.pl_name]
C=C.drop_duplicates('id'); C.to_csv('data/sample.csv',index=False)
c=C[C.kind=='cool']; print(C.kind.value_counts().to_dict(),'cool from EU only',(c.disc_facility=='EU').sum(),'mass known',c.mass.notna().sum(),'ecc known',c.ecc.notna().sum(),'om',c.om.notna().sum(),'t0 missing',(c.pl_tranmid.isna()&c.t0eu.isna()).sum(),'no Tmag',c.sy_tmag.isna().sum(),'Tmag<12.5',(c.sy_tmag<12.5).sum(),'dur missing',c.pl_trandur.isna().sum())
print(c[c.disc_facility=='EU'].pl_name.tolist()[:60])
