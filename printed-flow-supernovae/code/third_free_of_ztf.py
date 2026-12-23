"""Third program: how much of 'without ZTF' still rests on ZTF photometry"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from third_lib import *
t=pd.read_pickle(B+'work/sample.pkl'); q=pd.read_csv(D+'hsf/salt_fits.dat',sep=r'\s+',comment='#'); zb=set(q.TNS_name[q.bandpasses.str.contains('ztf')].astype(str)); w=main(t,sv=('HSF','CSP')); w['zb']=(w.sv=='HSF')&w.nm.isin(zb); a=main(t); a['zb']=(a.sv=='HSF')&a.nm.isin(zb); print('Hawaii supernovae with ZTF bands in the fit: %d of %d (sample without ZTF), %d of %d (in the 867)'%(w.zb.sum(),(w.sv=='HSF').sum(),a.zb.sum(),(a.sv=='HSF').sum()),flush=True)
for tag,d in (('Hawaii without any ZTF band + CSP2',w[~w.zb]),):
    s=Sky(d.reset_index(drop=True)); U,E,_=s.sphere(); print(tag,s.N,'lnB %.2f sphere along %.0f +- %.0f'%(s.lnB(),U@AX,np.sqrt(AX@E@AX)),flush=True)
print('RESULT third_free_of_ztf done')
