import numpy as np
def load(tic,sec,prod='QLP',col='SAP_FLUX',bits=4095):
    Z=np.load(f'data/lc_{tic}/all.npz'); k=f'{sec:04d}|{prod}|'; t=Z[k+'t']; q=Z[k+'q']; f=Z[k+col]
    g=np.isfinite(t)&np.isfinite(f)&((q&bits)==0 if prod=='QLP' else q==0); o={'t':t[g],'f':f[g]/np.nanmedian(f[g])}
    for c in ('SAP_BKG','SAP_X','SAP_Y','MOM_CENTR1','MOM_CENTR2'):
        if k+c in Z: o[c]=Z[k+c][g]
    return o
def binit(t,f,w):
    b=np.floor(t/w).astype(int); u,i=np.unique(b,return_inverse=True); n=np.bincount(i); m=np.bincount(i,f)/n; T=np.bincount(i,t)/n
    v=np.bincount(i,(f-m[i])**2)/np.maximum(n-1,1); return T,m,np.sqrt(v/n),n
SECS=(12,13,38,39,65,66,93,101)
def detrend(t,f,mask,brk=.3,win=1.6,kn=None):
    """slow trend per orbit piece: spline-like running polynomial fitted on unmasked points together with the inner template is done elsewhere; here a robust 2nd order in a sliding window"""
    out=np.full(len(t),np.nan); s=np.r_[0,np.nonzero(np.diff(t)>brk)[0]+1,len(t)]
    for a,b in zip(s[:-1],s[1:]):
        T=t[a:b]; F=f[a:b]; M=mask[a:b]; n=max(2,int((T[-1]-T[0])/2.5)); 
        from numpy.polynomial import chebyshev as C
        x=2*(T-T[0])/max(T[-1]-T[0],1e-6)-1; g=~M; deg=min(n+1,8)
        for _ in range(4):
            if g.sum()<deg+3: break
            c=C.chebfit(x[g],F[g],deg); r=F-C.chebval(x,c); sd=1.4826*np.median(np.abs(r[g]-np.median(r[g]))); g=(~M)&(np.abs(r)<4*sd)
        if g.sum()>=deg+3: out[a:b]=C.chebval(x,c)
    return out
