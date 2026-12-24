from r2phot import *; from r2bary import btjd; import csv
for f in('neo_times','allwise_times'):
    R=list(csv.DictReader(open('wise/%s.csv'%f))); m=np.array([float(r['mjd']) for r in R]); t=btjd(m,216.84147,-82.49878); g=np.ones(len(t),bool)
    if f[0]=='n': g=np.array([r['qual_frame']!='0' and float(r['qi_fact'] or 0)>0 and r['moon_masked'][:2]=='00' for r in R]); print('cc',sorted(set(r['cc_flags'] for r in R)))
    M,sM=model_mean(t); o=np.argsort(t); ep=np.cumsum(np.r_[1,np.diff(np.sort(t))>20]); print(f,'exposures',len(t),'good',g.sum(),'epochs',ep.max(),'t %.0f..%.0f'%(t.min(),t.max())); k=g&(M<-.002); print('in a predicted dip',k.sum(),'sum d2',(M[g]**2).sum(),'forecast sigma(A) at scatter 0.03: %.2f'%(.03/((M[g]**2).sum()+1e-12)**.5))
    for a in np.where(k)[0]: print('   %.3f M %.4f +-%.4f phi %.3f'%(t[a],M[a],sM[a],inph(t[a])))
