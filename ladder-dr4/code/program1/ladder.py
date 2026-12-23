"""SH0ES 2022 ladder by generalised least squares, from the public matrices."""
import numpy as np
from astropy.io import fits
D=(__import__('os').path.abspath(__import__('os').environ.get('WORK','work'))+'/program1/')
def load():
    y=fits.getdata(D+'ally_shoes_ceph_topantheonwt6.0_112221.fits').astype(float)
    L=fits.getdata(D+'alll_shoes_ceph_topantheonwt6.0_112221.fits').astype(float)
    C=fits.getdata(D+'allc.fits').astype(float)
    if L.shape[0]!=len(y): L=L.T
    return y,L,C
def solve(y,L,C):
    from scipy.linalg import cho_factor,cho_solve
    c=cho_factor(C); X=cho_solve(c,L); F=L.T@X; S=np.linalg.pinv(F); q=S@(X.T@y); r=y-L@q
    return q,S,float(r@cho_solve(c,r))
if __name__=='__main__':
    y,L,C=load(); print(y.shape,L.shape,C.shape,C.dtype,'asym',abs(C-C.T).max())
    n=L.shape[1]
    q,S,chi=solve(y,L,C); e=np.sqrt(np.diag(S)); print('chi2',chi,'dof',len(y)-n)
    for i in range(36,n): print(i,round(q[i],4),round(e[i],4))
    H=10**(q[-1]/5); print('H0 %.3f +- %.3f'%(H,H*np.log(10)/5*e[-1]))
    # rows that are external constraints: few nonzero entries with diagonal covariance near the end of the Cepheid block
    for i in range(len(y)):
        nz=np.nonzero(L[i])[0]
        if len(nz)==1: print('row',i,'par',nz[0],L[i,nz[0]],'y',round(y[i],4),'sig',round(C[i,i]**.5,4))
