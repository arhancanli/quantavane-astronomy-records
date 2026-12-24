# correction.py: from the fitted share to the corrected one, with the artificial samples (data/samples/*.csv) and the fits (logs/fits.log)
import re,os,sys
import numpy as np
from share_common import LOGS,DATA
def load(c):
    F=np.loadtxt(os.path.join(DATA,'samples',c+'.csv'),delimiter=',',skiprows=1); assert len(F)==200,(c,len(F)); return F
def fitted(key,log='fits.log'):
    for l in open(os.path.join(LOGS,log)):
        if l.startswith('RESULT %s |'%key):
            m=re.search(r'share ([\d.]+) \(([\d.]+) ([\d.]+)\) \[95%>([\d.]+) 95%<([\d.]+) P<.7 ([\d.]+) P<.8 ([\d.]+) P>1 ([\d.]+)',l); n=int(re.search(r'\| n (\d+) ',l)[1]); return [float(x) for x in m.groups()]+[n]
    raise SystemExit('no fit '+key)
def ladder(cells):
    T=np.array([int(c.split('_')[1])/100 for c in cells]); M=np.array([np.median(load(c)[:,0]) for c in cells]); b,a=np.polyfit(T,M,1); return T,M,a,b,[load(c)[:,0] for c in cells]
def reach(X,T,S,p):
    """true share at which a part p of the samples is fitted at X or higher (linear between the steps of the ladder; scatter of each step widened by a normal curve)"""
    from scipy.stats import norm
    q=np.array([norm.sf((X-np.median(s))/(1.4826*np.median(abs(s-np.median(s)))/2+s.std()/2)) for s in S]); return float(np.interp(norm.ppf(p),norm.ppf(q),T))
if __name__=='__main__':
    for key,cells,lab in (('main',['full_70','full_80','full_90','full_100','full_110'],'68 bursts'),('strict',['strict_70','strict_80','strict_90','strict_100'],'strict 60')):
        f=fitted(key); X=f[0]; T,M,a,b,S=ladder(cells); inv=lambda x:(x-a)/b
        print('RESULT %s | fitted %.3f (%.3f to %.3f), 5 percent mark %.3f | ladder %s | fitted = %.3f + %.3f x true | scatter %.3f'%(lab,X,f[1],f[2],f[3],' '.join('%.2f>%.3f'%z for z in zip(T,M)),a,b,np.mean([s.std() for s in S])))
        print('RESULT %s corrected | %.3f (%.3f to %.3f from the width of the fit; %.3f to %.3f from the scatter of the samples) | lower limit 95 percent: %.3f from the fit, %.3f from the samples'%(lab,inv(X),inv(f[1]),inv(f[2]),reach(X,T,S,.16),reach(X,T,S,.84),inv(f[3]),reach(X,T,S,.05)))
        for t,s in zip(T,S): print('  true %.2f: %d of %d samples are fitted at %.3f or higher; highest %.2f; distance %.1f scatters'%(t,(s>=X).sum(),len(s),X,s.max(),(X-np.median(s))/s.std()))
    f=fitted('main'); T,M,a,b,S=ladder(['full_70','full_80','full_90','full_100','full_110']); lab=dict(none_90='nothing lost, host part constant',telescope_90='dispersed bursts lost in the search',telescope3_90='the same, three times as strong',hosts_90='faint and dispersed hosts lost',losses_90='all losses',growth_90='host part grows, nothing lost',full_90='all losses and growth',full_90_smooth='same, less gas in halos',full_90_clumpy='same, more gas in halos',none_90_hostC25='nothing lost, published host part',full_90_hostC25='all, published host part')
    for c,l in lab.items():
        s=load(c)[:,0]; m=np.median(s); e=1.2533*s.std()/len(s)**.5; print('SCENARIO %s | %s | true 0.90 fitted %.3f +- %.3f, scatter %.3f | the 68 bursts corrected with it: %.3f, 5 percent mark %.3f'%(c,l,m,e,s.std(),.9+(f[0]-m)/b,.9+(f[3]-m)/b))
    for c,l in (('none_70','true 0.70, nothing lost, host part constant'),('full_70_smooth','true 0.70, all losses and growth, less gas in halos'),('full_80_smooth','true 0.80, all losses and growth, less gas in halos')): s=load(c)[:,0]; print('TEST %s | %s | fitted %.3f, highest %.2f, %d of %d samples reach %.3f'%(c,l,np.median(s),s.max(),(s>=f[0]).sum(),len(s),f[0]))
