import sys,io,json,pandas as pd,numpy as np; import tapr
T=pd.read_csv('data/sample.csv'); D=json.load(open('data/tic.json')); ids=set()
def gid(r):
    s=''.join(ch for ch in str(r.gaia_dr3_id).split('DR3')[-1] if ch.isdigit())
    return s if len(s)>12 else (str(D[r.hostname]['gaia']) if r.hostname in D and D[r.hostname].get('gaia') else '')
T['g3']=[gid(r) for r in T.itertuples()]; ids=sorted({g for g in T.g3 if g}); O=[]
for i in range(0,len(ids),100):
    q="select n.dr3_source_id,n.source_id,n.magnitude_difference,g.phot_g_mean_mag,g.parallax,g.parallax_error,g.ruwe,x.mass_flame,x.mass_flame_lower,x.mass_flame_upper,x.radius_flame,x.radius_flame_lower,x.radius_flame_upper,x.flags_flame,x.age_flame,x.teff_gspphot,s.mass_flame_spec,s.mass_flame_spec_lower,s.mass_flame_spec_upper,s.radius_flame_spec,s.radius_flame_spec_lower,s.radius_flame_spec_upper,s.flags_flame_spec,s.teff_gspspec from gaiadr4.dr3_neighbourhood n join gaiadr4.gaia_source g on g.source_id=n.source_id left join gaiadr4.ap_xp x on x.source_id=n.source_id left join gaiadr4.ap_rvs s on s.source_id=n.source_id where abs(n.magnitude_difference)<0.3 and n.dr3_source_id in (%s)"%','.join(ids[i:i+100])
    r=tapr.q(q); 
    if r.startswith('ERR'): print(r[:400]); sys.exit()
    O.append(pd.read_csv(io.StringIO(r),dtype={'dr3_source_id':str,'source_id':str}))
O=pd.concat(O).drop_duplicates('dr3_source_id'); T=T.merge(O,left_on='g3',right_on='dr3_source_id',how='left')
l1=np.log(T.mass_flame/T.radius_flame**3); l2=np.log(T.mass_flame_spec/T.radius_flame_spec**3); T['lr']=np.nanmean(np.c_[l1,l2],1)+np.log(1.41); T['ldiff']=l1-l2
T[['id','g3','source_id','phot_g_mean_mag','ruwe','parallax','lr','ldiff','mass_flame','radius_flame','flags_flame','mass_flame_spec','radius_flame_spec','flags_flame_spec','age_flame','sm','sr','kind']].to_csv('data/gaia.csv',index=False)
c=np.log(T.sm/T.sr**3)+np.log(1.41); print('ids',len(ids),'matched',len(O),'density for',T.lr.notna().sum(),'of',len(T),'| phot-spec robust scatter',1.4826*np.nanmedian(abs(T.ldiff-np.nanmedian(T.ldiff))),'median',np.nanmedian(T.ldiff),'| Gaia - catalogue median',np.nanmedian(T.lr-c),'rob',1.4826*np.nanmedian(abs(T.lr-c-np.nanmedian(T.lr-c))))
