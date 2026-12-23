"""First program: builds work/later.csv from the tables of the surveys. Supernovae with places, redshifts, light-curve numbers, overlap flags. Prints counts and redshift checks only, no distance against direction."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from first_lib import *; os.makedirs(HERE+'/work',exist_ok=True)
Z=D+'/ztfdr2/ztfsniadr2_lite/tables/'; a=pd.read_csv(Z+'snia_data.csv',index_col=0); h=pd.read_csv(Z+'globalhost_data.csv')
print('ZTF rows',len(a),'types',a.sn_type.value_counts().to_dict(),'sources',a.source.value_counts().to_dict()); print(a.groupby('source').redshift_err.median().to_dict())
a=a.merge(h[['ztfname','mass','ra_host','dec_host']],on='ztfname',how='left',validate='1:1')
a['mB']=-2.5*np.log10(a.x0)+10.635; k=-1.0857362/a.x0
a['v_mB']=(k*a.x0_err)**2; a['c_mx']=k*a.cov_x0_x1; a['c_mc']=k*a.cov_x0_c; a['c_xc']=a.cov_x1_c
z=pd.DataFrame(dict(survey='ZTF',name=a.iau_name.astype(str),alt=a.ztfname,ra=a.ra,dec=a.dec,zhel=a.redshift,ez=a.redshift_err,src=a.source,mjd=a.t0,mB=a.mB,x1=a.x1,c=a.c,v_mB=a.v_mB,v_x1=a.x1_err**2,v_c=a.c_err**2,c_mx=a.c_mx,c_mc=a.c_mc,c_xc=a.c_xc,mass=a['mass'],ebv=a.mwebv))
q=(a.sn_type=='snia-cosmo')&(a.lccoverage_flag==1)&(a.fitquality_flag==1)&(a.x1.abs()<3)&(a.c>-.2)&(a.c<.3)&(a.x1_err<1)&(a.c_err<.1)&(a.t0_err<1)
z['good']=q; print('ZTF after quality',q.sum(),z[q].src.value_counts().to_dict())
def hsf(f,tag):
    t=pd.read_csv(D+'/hsf/'+f,sep=r'\s+',comment='#'); t=t.loc[:,~t.columns.duplicated()]
    return pd.DataFrame(dict(survey=tag,name='20'+t.TNS_name.astype(str),alt=t.bandpasses,ra=t.RA,dec=t.DEC if 'DEC' in t else t.Dec,zhel=t.z_hel,ez=t.e_z,src='hsf',mjd=t.t0 if 't0' in t else t.Tmax,mB=t.DM,v_mB=t.e_DM**2,ebv=t.MWebv,good=True))
s=hsf('salt_fits.dat','HSF'); e=hsf('ebv_fits.dat','HSFebv')
c=pd.read_csv(D+'/csp/B_all_noj21.csv',sep=r'\s+'); print('CSP',len(c),c['sample'].value_counts().to_dict(),c.subtype.value_counts().to_dict())
p=pd.read_csv(D+'/csp/csp_sncoords.csv'); c=c.merge(p[['sn','snra','sndec']].drop_duplicates('sn'),on='sn',how='left'); c=c[c['sample']=='CSPII']
cc=pd.DataFrame(dict(survey='CSP2',name=c.sn,alt='',ra=c.snra,dec=c.sndec,zhel=c.zhel,ez=1e-4,src='csp',mjd=np.nan,mB=c.Mmax,x1=c.st-1,c=c.BV,v_mB=c.eMmax**2,v_x1=c.est**2,v_c=c.eBV**2,c_mx=0.,c_mc=c.covBV_M,c_xc=0.,mass=c.m,ebv=c.EBVmw))
cc['good']=((c.subtype=='Ia')&(c.st>.5)&(c.BV<.5)&(c.quality>.5)).values; print('CSP-II rows',len(cc),'without place',cc.ra.isna().sum(),'good',cc.good.sum())
t=pd.concat([z,s,e,cc],ignore_index=True); t=t[t.ra.notna()&t.zhel.notna()]
n=unit(t.ra.values,t.dec.values); t['l'],t['b']=eq2gal(t.ra.values,t.dec.values); t['zcmb']=zcmb(t.zhel.values,unit(t.l.values,t.b.values))
# same object in two surveys (within 5 arcsec) or a CF4 galaxy with a supernova distance within 2 arcmin and 600 km/s
zi=t[(t.survey=='ZTF')]; nz=unit(zi.ra.values,zi.dec.values); t['inZTF']=False; oth=t.survey!='ZTF'
dd=n[oth]@nz.T; t.loc[oth,'inZTF']=dd.max(1)>np.cos(np.radians(5/3600)); best=zi.index[dd.argmax(1)]
cm=t[(t.survey=='HSF')&t.inZTF].index; pos=np.flatnonzero(oth); mp=dict(zip(t.index[oth],best)); df=np.array([t.zhel[i]-t.zhel[mp[i]] for i in cm if t.src[mp[i]]=='z_gal'])*CL
print('K4 same supernovae HSF and ZTF:',len(cm),'with z_gal',len(df),'heliocentric difference km/s median %.0f, 16-84 %s, above 600: %d'%(np.median(df),np.percentile(df,[16,84]).round(0),(abs(df)>600).sum()))
o=pd.read_csv(D+'/hsf/salt_fits.dat',sep=r'\s+',comment='#'); print('K4 my CMB redshift against the HSF column, km/s: max',np.abs(t[t.survey=='HSF'].zcmb.values-o.z_cmb.values).max()*CL)
c4=pd.read_csv(D+'/cf4/snia_gal.tsv',sep='\t',comment='#').iloc[2:].apply(pd.to_numeric,errors='coerce').dropna(subset=['RAJ2000']); n4=unit(c4.RAJ2000.values,c4.DEJ2000.values)
hit=((n@n4.T)>np.cos(np.radians(2/60)))&(np.abs(t.zcmb.values[:,None]*CL-c4.Vcmb.values[None])<600); t['inCF4']=hit.any(1)
g4=pd.read_csv(D+'/cf4/groups.tsv',sep='\t',comment='#',low_memory=False)
print('CF4 galaxies with a supernova distance',len(c4)); print(t[t.good].groupby('survey').agg(n=('name','size'),inZTF=('inZTF','sum'),inCF4=('inCF4','sum')))
t.to_csv(HERE+'/work/later.csv',index=False)
m=t[t.good&~t.inCF4&(t.zcmb>.015)&(t.ebv<.2)&(t.survey!='HSFebv')&~(t.survey.eq('ZTF')&~t.src.eq('z_gal'))]
for hi in (.0506,.0678,.1): print('z .015 to',hi,'all',m[m.zcmb<hi].groupby('survey').size().to_dict(),'not in ZTF',m[(m.zcmb<hi)&~m.inZTF].groupby('survey').size().to_dict())
w=m[(m.zcmb<.0678)]; print(w.groupby('survey').agg(dmin=('dec','min'),dmed=('dec','median'),south=('dec',lambda x:(x<0).sum()),far=('dec',lambda x:(x<-30).sum()),zmed=('zcmb','median'),ebv=('ebv','median'))); print('HSF MJD',s.mjd.min(),s.mjd.max(),'ZTF',z.mjd.min(),z.mjd.max())
