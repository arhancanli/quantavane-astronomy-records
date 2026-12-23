"""season phases of the 2nd harmonic. phase in cycles of P (half-period ambiguity handled by caller)"""
import numpy as np
def fitz(t,m,e,f,K=4,ref=None):
    # harmonics of f: 1,2,4 ; returns complex z2, var per axis, chi2r, a0
    ph=2*np.pi*((t*f)%1.0); c=[np.ones_like(t)]
    for k in range(1,K+1): c+= [np.cos(k*ph),np.sin(k*ph)]
    X=np.array(c).T/e[:,None]; y=m/e
    A=X.T@X; A[np.diag_indices_from(A)]*=1+1e-9
    b=np.linalg.solve(A,X.T@y); r=y-X@b; dof=max(len(t)-len(b),1); s2=(r@r)/dof
    C=np.linalg.inv(A)*max(s2,1.0)
    return b,C,s2
def clip(t,m,e,f,K=4):
    k=np.ones(len(t),bool)
    for _ in range(3):
        b,C,s2=fitz(t[k],m[k],e[k],f,K); ph=2*np.pi*((t*f)%1.0); M=b[0]+sum(b[2*j-1]*np.cos(j*ph)+b[2*j]*np.sin(j*ph) for j in range(1,K+1))
        r=(m-M); s=1.4826*np.median(np.abs(r[k]))+1e-4; k2=np.abs(r)<4*s
        if (k2==k).all() or k2.sum()<2*K+4: break
        k=k2
    return k
def seasons(t,m,e,f,K=4,gap=60,nmin=14,maxlen=400,edges=None):
    """returns rows: tmean, tau (time shift in days of 2nd-harmonic minimum rel. to phase 0 at t=0 of freq f, modulo P/2), err, amp2, n, mean mag"""
    o=np.argsort(t); t,m,e=t[o],m[o],np.maximum(e[o],0.003); out=[]
    br=np.where(np.diff(t)>gap)[0]+1 if edges is None else np.searchsorted(t,edges)
    for i in np.split(np.arange(len(t)),br):
        if len(i)<nmin: continue
        kk=K if len(i)>=3*(2*K+1) else 2
        try: k=clip(t[i],m[i],e[i],f,kk); b,C,s2=fitz(t[i][k],m[i][k],e[i][k],f,kk)
        except Exception: continue
        a,s=b[3],b[4]; A=np.hypot(a,s); va=(a*a*C[4,4]+s*s*C[3,3]-2*a*s*C[3,4])/A**2/A**2  # var of angle
        # mag max (light minimum) where cos(2ph - phi) = 1 : phi=atan2(s,a)
        phi=np.arctan2(s,a); out.append((t[i][k].mean(),phi/(4*np.pi)/f,np.sqrt(va)/(4*np.pi)/f,A,k.sum(),b[0]))
    return np.array(out).reshape(-1,6)
