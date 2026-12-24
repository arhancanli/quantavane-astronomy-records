# printed_errors.py: the bursts in the published distribution when the printed errors of its numbers are folded in
#   python printed_errors.py [draws] ["the 68" or "strict 60"]
# share 0.93 +- 0.07, part in halos 0.165 +- 0.09, host mu 4.90 +- 0.19, sigma 0.53 +- 0.15 (independent draws), halo of the Milky Way 10 to 60
import subprocess,sys
from scipy.stats import binom,norm
from share_common import *
K=int(sys.argv[1]) if len(sys.argv)>1 else 400
for lab,keep in (('the 68',lambda r:r['used']=='1'),('strict 60',lambda r:r['strict']=='1')):
    if len(sys.argv)>2 and lab not in sys.argv[2:]: continue
    rng=np.random.default_rng(4); fn=os.path.join(TMP,'places_%s.in'%lab.split()[-1]); n=write_list(fn,rows(keep),sim=True); c=[]; q=[]
    for k in range(K):
        p=['share=%.4f'%rng.normal(.93,.07),'F=%.4f'%np.clip(rng.normal(.165,.09),.02,.45),'mu=%.4f'%rng.normal(4.90,.19),'sig=%.4f'%max(.15,rng.normal(.53,.15)),'h=%.2f'%rng.uniform(10,60),'a=0']
        o=subprocess.run([FIT,fn,'fixed','0','model=2']+p,capture_output=True,text=True).stdout; u=np.array([float(l.split()[3]) for l in o.split('\n') if l and l[0]!='#']); assert len(u)==n
        c.append(((u<.05)|(u>.95)).sum()); q.append(2*norm.sf(abs(norm.ppf(np.clip(u,1e-6,1-1e-6)).mean()*n**.5)))
    c=np.array(c); print('RESULT printed_errors | %s | n %d, draws %d | outside the middle 90 percent: median %.0f, 5 to 95 percent of draws %.0f to %.0f, expected %.1f | averaged chance %.3f | averaged location p %.3f'%(lab,n,K,np.median(c),*np.percentile(c,[5,95]),.1*n,binom.sf(c-1,n,.1).mean(),np.mean(q)),flush=True)
