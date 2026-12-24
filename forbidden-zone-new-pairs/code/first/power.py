# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
import sys,numpy as np
P=lambda a,q:np.round(np.percentile(a,q),1)
for tr,s in (('G',101),('N',202)):
    a=np.load(S_+f'sims_{tr}_{s}.npy').reshape(-1,5,8); print('truth',{'G':'GAP + spin change','N':'NO GAP, spins mass-blind'}[tr],len(a))
    for i,n in enumerate((20,30,40,50,60)):
        x=a[:,i]; print(' nD=%d nS~%d | A med %s 5-95%% %s, >=3: %.2f <=-3: %.2f ess %.0f | n50 %s | B med %s 5-95%% %s >=3: %.2f <=-3: %.2f'%(n,x[:,6].mean(),P(x[:,0],50),P(x[:,0],[5,95]),(x[:,0]>=3).mean(),(x[:,0]<=-3).mean(),np.median(x[:,1]),P(x[:,3],[5,50,95]),P(x[:,4],50),P(x[:,4],[5,95]),(x[:,4]>=3).mean(),(x[:,4]<=-3).mean()))
