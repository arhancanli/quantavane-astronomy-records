# Second program: template: d(u) (speed, by normal scores) and e(u) (direction) for each birth population, in u bins
import numpy as np,glob,sys
from scipy.stats import norm
D='./'
E=np.array([.12,.3,.5,.8,1.3,2.,3.2,6.,14.])
def scores(x,w):
    o=np.argsort(x);c=(np.cumsum(w[o])-.5*w[o])/w.sum();z=np.empty_like(x);z[o]=norm.ppf(np.clip(c,1e-6,1-1e-6));return z
def resp(x,z,w):
    # mean of dz/dx : slope of scores under a common shift; central difference of the weighted cdf
    o=np.argsort(x);xs=x[o];C=np.cumsum(w[o]);C/=C[-1];h=.06;t=xs
    zz=norm.ppf(np.clip(np.interp(t+h,xs,C),1e-5,1-1e-5))-norm.ppf(np.clip(np.interp(t-h,xs,C),1e-5,1-1e-5))
    k=(C>.005)&(C<.995);return (zz[k]*w[o][k]).sum()/w[o][k].sum()/2/h
def fit(S,vmax=2.,vmin=.05):
    s,vt,T,Tv2,c2p,sb2,W=S.astype(float);out=[]
    for a,b in zip(E[:-1],E[1:]):
        k=(s>a)&(s<b)&(vt<vmax)&(vt>vmin)&(W>0);x=np.log(vt[k]);w=W[k];z=scores(x,w);t=T[k];r=resp(x,z,w)
        d=(w*z*t).sum()/(w*t*t).sum()/r
        c=(w*c2p[k]).sum()/w.sum();sb=sb2[k];num=(w*(sb*Tv2[k]-c*sb*2*t)).sum();e=num/(w*sb*sb).sum()
        out.append((d,e,c,np.sqrt((w*vt[k]**2).sum()/w.sum()),np.exp((w*x).sum()/w.sum()),(w*2*t*sb).sum()/(w*sb*sb).sum(),(w*vt[k]**2*(sb*Tv2[k]-c*sb*2*t)).sum()/(w*vt[k]**2*sb*sb).sum()))
    return np.array(out)
if __name__=='__main__':
    # columns: 0 d speed, 1 e direction, 2 c=<cos2psi>, 3 rms v, 4 median v, 5 shape h (excess of pairs along the field), 6 v2-weighted e
    print('u bins',E);R={};A={}
    for m in ['Unth','Unsu','Ubth','Uqth','Ubsu','Uqsu','Urth','qmix']:
        for f in sorted(glob.glob(D+f'sim_{m}_*.npy')): A[m,int(f.split('_')[-1][:-4])]=fit(np.load(f))
    base=dict(Unth=None,Unsu=None,Ubth='Unth',Uqth='Unth',Ubsu='Unsu',Uqsu='Unsu',Urth='Unth',qmix=None)
    for m in base:
        S=[s for (q,s) in A if q==m];b=base[m]
        r=np.array([A[m,s]-(np.where([1,1,0,0,0,1,1],A[b,s],0) if b and (b,s) in A else 0) for s in sorted(S)])
        if not len(r): continue
        n=len(r);R[m]=r.mean(0);er=r.std(0,ddof=1)/np.sqrt(n) if n>1 else 0*r[0]
        print(m,'seeds',n,'(Newton with the same seeds subtracted)' if b else '')
        for j,l in ((0,'d'),(1,'e'),(5,'h shape'),(6,'e v2-weighted'),(2,'c')): print('   ',l,np.round(R[m][:,j],3),'err',np.round(er[:,j],3) if j!=2 else '')
    np.savez(D+'template.npz',E=E,**R)
