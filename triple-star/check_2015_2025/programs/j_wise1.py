from r2phot import *; from r2bary import btjd; import csv
R=list(csv.DictReader(open('wise/neo_out.csv'))); F=lambda r,k:float(r[k]) if r[k] not in('','null') else np.nan
g=[r for r in R if r['qual_frame']!='0' and F(r,'qi_fact')>0 and r['moon_masked'][:2]=='00' and F(r,'saa_sep')>0]; t=btjd(np.array([F(r,'mjd') for r in g]),216.84147,-82.49878); print('rows',len(R),'good',len(g)); M,_=model_mean(t); q=(np.abs(inph(t))>.12)&(M>-3e-4); ep=np.round((t-455)/182.5)
for b in('w1mpro','w2mpro'):
    m=np.array([F(r,b) for r in g]); f=10**(-.4*(m-np.nanmedian(m[q]))); y=f.copy()
    for e in np.unique(ep): y[ep==e]/=np.nanmedian(f[q&(ep==e)])
    y-=1; e=q&np.isfinite(y); near=e&(np.abs(ep)<.5); sd=1.4826*np.median(np.abs(y[e])); print(b,'median %.3f'%np.nanmedian(m[q]),'scatter %.4f (std clipped %.4f) printed error %.3f; exposures of the 2016 epoch outside %d, their scatter %.4f'%(sd,y[e][np.abs(y[e])<5*sd].std(),np.nanmedian([F(r,b[:2]+'sigmpro') for r in g]),near.sum(),y[near].std()),'chi2 bad: |y|>5sd',(np.abs(y[e])>5*sd).sum()); o=ordinary(t); k=np.isfinite(y)&(M>-3e-4); print('   ordinary eclipse size B %.2f+-%.2f'%((y[k]*o[k]).sum()/(o[k]**2).sum(),sd/(o[k]**2).sum()**.5)); print('   forecast sigma(A) %.2f'%(sd/.002508**.5))
