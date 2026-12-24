from r9_family import *
import glob
A,AT,D,pic,cv,c=go('log19',sorted(glob.glob(C+'/chain_log19_*.npz')))
for cut in(-7,-5.):
    for t,s in(('picture',pic&(D['L']>cut)),('+dVr',cv&(D['L']>cut))): print('lnL >',cut,t,s.sum(),'along -33.7',q(D['m1'][s,1]),'-31.5',q(D['m1'][s,3]),'across',q(D['m2'][s,3]),'dist pc -33.7',q(D['dd'][s,1],'%.0f'),'-31.5',q(D['dd'][s,3],'%.0f'),'share agree (3 sigma) %.4f'%((c[s]<20).mean()),'dvr slope -33.7 to -31.5',q((D['vr'][s,3]-D['vr'][s,1])/2.2,'%.2f'))
r=np.corrcoef(D['dd'][pic,3],D['m1'][pic,3])[0,1]; p=np.polyfit(D['dd'][cv,3],D['m1'][cv,3],1); print('correlation distance offset - along offset %.2f'%r,' slope mas/yr per 100 pc %.3f, at zero distance offset %.3f'%(p[0]*100,p[1]))
n=0
for x in np.unique((A[pic&(c<20)][:,0]*50).round()/50): s=pic&(c<20)&(np.abs(A[:,0]-x)<.011); print('  time of the surviving states %.2f Gyr: %d'%(x,s.sum()),'M',q(D['lM'][s],'%.1f'),'b',q(D['b'][s],'%.0f')); n+=1
