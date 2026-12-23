"""makes work/table_867.csv from the tables of the surveys (folder sources, see README): name, place, redshift, distance modulus and error, survey, flags.
Distance modulus for H0 = 100 km/s/Mpc: magnitude minus zero point and light-curve terms of its survey, as fitted here under the ordinary model; the free slope with redshift is NOT taken off.
Its error holds measurement and the scatter of the survey, no velocities. Also writes data/names.csv (names, survey and flags only)."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from third_lib import *
t=samples(); t['nm']=t.nm.astype(str); q=pd.read_csv(D+'hsf/salt_fits.dat',sep=r'\s+',comment='#'); zb=set(q.TNS_name[q.bandpasses.str.contains('ztf')].astype(str)); iau=pd.read_csv(D+'ztfdr2/ztfsniadr2_lite/tables/snia_data.csv',index_col=0).set_index('ztfname').iau_name.fillna('').astype(str)
A=main(t); s=Sky(A); C=s.FF*s.L+s.cN(); Ci=np.linalg.inv(C); b=np.linalg.solve(s.X.T@Ci@s.X,s.X.T@Ci@s.y); keep=np.ones(s.X.shape[1],bool)
for j in range(s.X.shape[1]):
    for v in pd.unique(A.sv):
        if np.allclose(s.X[:,j],(A.sv==v)*(s.zc-.04)*50): keep[j]=False
mu=A.m.values-s.X[:,keep]@b[keep]; full={'ZTF':'ZTF DR2','HSF':'Hawaii Supernova Flows','CSP':'Carnegie Supernova Project II'}
name=lambda d: ['SN'+iau[n] if v=='ZTF' and len(iau[n])>3 else ('SN20'+n if v=='HSF' else n) for n,v in zip(d.nm,d.sv)]
T=pd.DataFrame(dict(name=name(A),survey_name=A.nm,ra=A.ra,dec=A.de,z_hel=A.zh,z_cmb=A.zc.round(6),distance_modulus=mu.round(4),e_distance_modulus=np.sqrt(s.out).round(4),survey=A.sv.map(full),ztf_photometry=((A.sv=='ZTF')|((A.sv=='HSF')&A.nm.isin(zb))).astype(int),milky_way_ebv=A.ebv))
T.to_csv(B+'work/table_867.csv',index=False); e=T.distance_modulus-modmu(A.zh.values,A.zc.values); print('rows',len(T),T.survey.value_counts().to_dict(),'with ZTF photometry',T.ztf_photometry.sum(),'scatter around the Hubble line %.3f, median error %.3f'%(e.std(),T.e_distance_modulus.median()))
H=main(t,src=('z_snid','z_nonSEDm','z_SEDm')); H=H[H.sv=='ZTF']; N=pd.concat([T[['name','survey_name','survey','ztf_photometry']].assign(sample='867'),pd.DataFrame(dict(name=name(H),survey_name=H.nm,survey='ZTF DR2',ztf_photometry=1,sample='318 without host redshift'))]); N.to_csv(B+'data/names.csv',index=False); print('names',len(N),'unique',N.survey_name.nunique()); print('RESULT make_table done')
