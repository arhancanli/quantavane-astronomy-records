"""Third program: calibration and selection of ZTF, sub-samples, one region left out"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from third_lib import *
t=pd.read_pickle(B+'work/sample.pkl'); A=main(t); res=[]
def show(tag,q,extra=None,**k):
    s=Sky(q,extra=extra,**k); U,E,O=s.sphere(); x,V=s.vec((s.n@AX)[:,None],0*s.L); b=s.lnB(); res.append((tag,b,U@AX)); print('%-52s n %4d lnB %5.2f sphere %4.0f +- %3.0f simple %4.0f +- %3.0f'%(tag,len(q),b,U@AX,np.sqrt(AX@E@AX),x[0],np.sqrt(V[0,0])),flush=True); return s
isz=(A.sv=='ZTF').values*1.; sd=np.sin(np.radians(A.de.values)); am=1/np.cos(np.radians(A.de.values-33.36)); z5=(A.zc.values-.04)*50
gz=t[(t.sv=='ZTF')&(t.src=='z_gal')]
print('--- 1 magnitude dipole along the printed axis by distance: flow falls as 1/z, calibration constant, magnitude limit grows with z')
for nm,sv in (('all',('ZTF','HSF','CSP')),('ZTF',('ZTF',))):
    q=main(t,hi=.13,sv=sv); s=Sky(q); ed=[.015,.025,.035,.05,.0678,.1,.13]; k=len(ed)-1; M=np.stack([((s.zc>=ed[i])&(s.zc<ed[i+1]))*(s.n@AX) for i in range(k)],1); Z=s.basis(); C=Z.T@(np.diag(s.out)+s.FF*(.25*s.L)+np.diag((s.F*200)**2))@Z; Ci=np.linalg.inv(C); G=Z.T@M; V=np.linalg.inv(G.T@Ci@G); b=V@(G.T@Ci@(Z.T@s.y)); zm=np.array([s.zc[(s.zc>=ed[i])&(s.zc<ed[i+1])].mean() for i in range(k)]); Fm=np.array([s.F[(s.zc>=ed[i])&(s.zc<ed[i+1])].mean() for i in range(k)])
    print(nm,'n',len(q),'mag per unit cosine',b.round(3),'+-',np.sqrt(np.diag(V)).round(3),'printed flow would give',(-419*Fm).round(3)); Vi=np.linalg.inv(V); 
    for name,h_ in (('no dipole',0*zm),('flow 1/z',-Fm*1e3),('constant',np.ones(k)),('growing with z',zm*20)):
        a=(h_@Vi@b)/(h_@Vi@h_) if h_.any() else 0; e=b-a*h_; print('   shape %-15s best size %.3f chi2 %.1f'%(name,a,e@Vi@e),'for %d'%(k-1 if h_.any() else k))
    F2=np.stack([-Fm*1e3,np.ones(k)],1); W=np.linalg.inv(F2.T@Vi@F2); x=W@(F2.T@Vi@b); print('   flow and constant together: flow %.0f +- %.0f km/s, constant %.3f +- %.3f'%(x[0]*1e3,np.sqrt(W[0,0])*1e3,x[1],np.sqrt(W[1,1])))
print('--- 2 do light-curve numbers of ZTF drift along the axis (a drift is a calibration or selection sign)')
for hi in (.05,.0678):
    q=main(t,hi=hi,sv=('ZTF',)); n=gx(q.l.values,q.b.values)@AX
    for v in ('x1','col','mass','ebv'):
        y=q[v].values; k=np.isfinite(y); X=np.stack([np.ones(k.sum()),n[k],(q.zc.values[k]-.04)*50],1); b=np.linalg.lstsq(X,y[k],rcond=None)[0]; e=y[k]-X@b; se=e.std()*np.sqrt(np.linalg.inv(X.T@X)[1,1]); print('   z<%.4f %-5s slope per unit cosine %.4f +- %.4f (%.1f sigma)'%(hi,v,b[1],se,b[1]/se))
print('--- 3 free terms'); s0=show('main',A)
show('sin dec of ZTF free (constant magnitude)',A,(isz*sd)[:,None]); show('air mass of ZTF, constant and with z',A,np.stack([isz*am,isz*am*z5],1)); show('dust, constant and with z',A,np.stack([A.ebv.values,A.ebv.values*z5],1)); show('free dipole growing with z',A,(s0.n@AX*z5)[:,None]); show('free magnitude dipole, all three axes',A,s0.n)
P=SkyCoord(A.ra.values*u.deg,A.de.values*u.deg); sdss=((A.b.values>30)&(A.de.values>-2)&(A.de.values<65)&(A.ra.values>115)&(A.ra.values<250))*1.; show('own zero point inside the SDSS area',A,sdss[:,None]); bd=np.digitize(A.de.values,[0,20,45]); show('ZTF own zero point in 4 declination bands',A,np.stack([isz*(bd==i) for i in range(3)],1)); print('   band means are free; numbers per band',np.bincount(bd[isz>0])); mo=((A['t'].values-58119)//182.6); show('ZTF own zero point per half year',A,np.stack([isz*(mo==i) for i in np.unique(mo[isz>0])[1:]],1)); show('broken stretch relation',A,broken=True)
print('--- 4 sub-samples')
show('CF4 overlap 10 arcmin, 1000 km/s',main(samples(cf4_arcmin=10.,cf4_kms=1000.))); show('|b|>25',A[A.b.abs()>25].reset_index(drop=True)); show('host below 1e10',A[(A.sv!='ZTF')|(A.mass<10)].reset_index(drop=True)); show('host above 1e10',A[(A.sv!='ZTF')|(A.mass>=10)].reset_index(drop=True)); show('ZTF host below 1e10 only',A[(A.sv=='ZTF')&(A.mass<10)].reset_index(drop=True)); show('ZTF host above 1e10 only',A[(A.sv=='ZTF')&(A.mass>=10)].reset_index(drop=True)); show('ZTF colour below 0.05',A[(A.sv=='ZTF')&(A.col<.05)].reset_index(drop=True)); show('ZTF colour above 0.05',A[(A.sv=='ZTF')&(A.col>=.05)].reset_index(drop=True))
for a,b,c_ in ((58100,58500,'2018'),(58500,58850,'2019'),(58850,59300,'2020')): show('ZTF season '+c_,A[(A.sv=='ZTF')&(A['t']>=a)&(A['t']<b)].reset_index(drop=True))
print('--- 5 leave one region out (declination -90,-10,25,90 x four quarters of right ascension)'); db=np.digitize(A.de.values,[-10,25]); rb=(A.ra.values//90).astype(int); lo=[]
for i in range(3):
    for j in range(4): k=(db==i)&(rb==j); lo.append((show('without dec band %d RA quarter %d (%d)'%(i,j,k.sum()),A[~k].reset_index(drop=True)),)); 
r=[x for x in res if x[0].startswith('without dec')]; print('leave-one-out lnB from %.2f to %.2f, speed %.0f to %.0f'%(min(x[1] for x in r),max(x[1] for x in r),min(x[2] for x in r),max(x[2] for x in r)))
print('--- 6 other light-curve fits of the ZTF release')
for f_ in ('snia_data_phase-10to40_gr_salt2-T21.csv','snia_data_phase-10to40_gri_salt2-2.4.csv','snia_data_phase-10to40_gri_salt3.csv','snia_data_phase-10to40_gr_salt3.csv','snia_data_phase-10to30_gri_salt2-T21.csv','snia_data_phase0to40_gri_salt2-T21.csv','snia_data_phase-20to50_gri_salt2-T21.csv'):
    try: show(f_[9:-4],main(samples(ztf_table=f_)))
    except Exception as e: print(f_,'failed',repr(e)[:150])
print('RESULT third_ztf done')
