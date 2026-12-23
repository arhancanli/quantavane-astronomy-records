import sys; sys.path.insert(0,__file__.rsplit('/',1)[0])
import numpy as np,glob,os,combine as C; from scipy.stats import spearmanr
K={};W={};SN={}
for f in sorted(glob.glob(C.H+'/data/lvk/post/*.npz')):
    n=os.path.basename(f)[:-4]; z=np.load(f); s=np.zeros((len(z['s']),6)); s[:,4:6]=z['s']; K[n]=C.logL(s,3000); a=np.percentile(z['s'][:,1],[5,50,95]); W[n]=(a[2]-a[0],a[1]); SN[n]=float(z['snr'])
np.savez(C.H+'/data/lvk/kde.npz',**K)
bad=('GW191109_010717','GW200208_130117'); A=[n for n in K if n not in bad]; O=[n for n in A if n<'GW2404']; B=[n for n in A if n>'GW2404']
def p(t,L): r=C.stats(sum(K[n] for n in L)); print('%-34s n=%d dtau %+.3f [%.3f,%.3f] dfreq %+.3f nominal quantile %.3f'%(t,len(L),r['t'][1],r['t'][0],r['t'][2],r['f'][1],r['Q']),flush=True)
p('LVK all (published +0.07 +.06 -.05)',A); p('GWTC-4.0 (published +0.17 +-.11)',O); p('O4b',B); p('all without GW250114 (publ. +0.11)',[n for n in A if n!='GW250114_082203'])
hi=[n for n in A if SN[n]>=20]; lo=[n for n in A if SN[n]<20]; p('SNR>=20',hi); p('SNR<20',lo); w=[W[n][0] for n in A]; m=[W[n][1] for n in A]; print('rank corr width-median %.2f'%spearmanr(w,m)[0],'mean single-event median %.3f'%np.mean(m))
