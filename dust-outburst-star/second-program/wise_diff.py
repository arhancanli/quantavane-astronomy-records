"""usage: wise_diff.py LABELS.. | control. Position of the changed light (free position of the variable part; Gaia frame) and difference pictures."""
import sys; sys.path.insert(0,'./code')
import numpy as np,json
from scipy.optimize import minimize
from wise_fit import Band,S,H
def position(s,k,ref,frames=None,start=(0.,0.)):
    w0=s.fit(k,split=tuple(start),refv=ref,nit=4,frames=frames,dip=True)['wt']          # weights fixed once, so that chi2 values can be compared
    f=lambda p:s.fit(k,split=(p[0],p[1]),refv=ref,nit=1,frames=frames,dip=True,w0=w0)['chi']
    # quadratic surface by Gauss-Newton on chi2 with finite differences
    p=np.array(start,float); h=0.4
    for it in range(4):
        c0=f(p); g=np.zeros(2); H2=np.zeros((2,2)); fp=[f(p+h*np.eye(2)[a]) for a in (0,1)]; fm=[f(p-h*np.eye(2)[a]) for a in (0,1)]
        for a in (0,1): g[a]=(fp[a]-fm[a])/2/h; H2[a,a]=(fp[a]+fm[a]-2*c0)/h**2
        c=f(p+h*np.array([1,1])); H2[0,1]=H2[1,0]=(c-fp[0]-fp[1]+c0)/h**2
        if np.linalg.eigvalsh(H2).min()<=0: return p,np.array([99,99.]),c0
        d=-np.linalg.solve(H2,g); d*=min(1,1.5/np.hypot(*d)); p=p+d
        if np.hypot(*d)<0.01: break
        if np.hypot(*p)>8: break
    npx=1.0; C=np.linalg.inv(H2/2); return p,np.sqrt(np.diag(C)),c0
def picture(s,k,before,after,step=1.0,half=20):
    """mean of (pixel - fitted constant scene without the target) at the sky grid, same-sense visits, before and after"""
    n=int(2*half/step)+1; out=[]
    for V in (before,after):
        num=np.zeros((n,n)); den=np.zeros((n,n))
        for m in range(s.M):
            if s.visit[m] not in V or not s.ok[m,k]: continue
            d=s.P[m,k]; px,py=s.XY[m,s.ids[k]]+s.sh[m]-s.O[m,k]; J=np.linalg.inv(s.jac(m)); off=np.einsum('ab,bij->aij',J,np.array([s.xx-px,s.yy-py])); sky=np.nanmedian(d)
            u=np.isfinite(d); ix=(off[0][u]+half)/step; iy=(off[1][u]+half)/step; v=d[u]-sky
            for dx in range(-2,3):
                for dy in range(-2,3):
                    jx=np.rint(ix).astype(int)+dx; jy=np.rint(iy).astype(int)+dy; w=np.exp(-0.5*((jx-ix)**2+(jy-iy)**2)*(step/1.1)**2); q=(jx>=0)&(jx<n)&(jy>=0)&(jy<n); np.add.at(num,(jy[q],jx[q]),(w*v)[q]); np.add.at(den,(jy[q],jx[q]),w[q])
        out.append(num/np.where(den>0,den,np.nan))
    return out
