"""Photometric-parallax fit of Milky Way Cepheids (Riess 2021 eq. 2-4): M at logP=1 and solar metallicity, and a common parallax shift."""
import csv,numpy as np
D=(__import__('os').path.abspath(__import__('os').environ.get('WORK','work'))+'/program1/')
def fit(pi,spi,m,sm,logP,feh,b,Z,sint=0.06,d0=0.,sd0=10.,free=True):
    """pi in uas (bias-corrected). returns M,sM,delta,sdelta,chi2,resid(uas),sig"""
    M,d=-5.9,d0
    k=0.2*np.log(10)
    for _ in range(30):
        ph=1e6*10**(-0.2*(m-M-b*(logP-1)-Z*feh+5))*1.0   # uas: pi[as]=10^(-0.2(mu+5))
        s=np.sqrt(spi**2+(k*ph)**2*(sm**2+sint**2))
        A=np.c_[k*ph,np.ones(len(pi))]; y=pi-ph; W=1/s**2
        F=(A.T*W)@A; r=(A.T*W)@y
        if free: F[1,1]+=1/sd0**2; r[1]+=d0/sd0**2
        else: F=F[:1,:1]; r=r[:1]-F[0,0]*0-(A[:,0]*W*d0).sum()
        x=np.linalg.solve(F,r); M+=x[0]*1.0
        if free: d=x[1]
        if abs(x[0])<1e-7: break
    C=np.linalg.inv(F); ph=1e6*10**(-0.2*(m-M-b*(logP-1)-Z*feh+5)); res=pi-ph-d
    s=np.sqrt(spi**2+(k*ph)**2*(sm**2+sint**2)); chi=float((res**2/s**2).sum())+(((d-d0)/sd0)**2 if free else 0)
    return M,C[0,0]**.5,d,(C[1,1]**.5 if free else 0.),chi,res,s
def r21():
    R=[r for r in csv.DictReader(open(D+'ceph_r21.csv'))]
    return R
if __name__=='__main__':
    R=[r for r in r21() if '∗' not in r['flag']]; f=lambda k:np.array([float(r[k]) for r in R])
    print('C2 stars',len(R)); a=dict(pi=1e3*f('pi_edr3'),spi=1e3*f('s_edr3'),m=f('mW'),sm=f('smW'),logP=f('logP'),feh=f('FeH'))
    for t,b,Z,free in (('R21 b=-3.26 Z=-.17',-3.26,-.17,True),('R21, delta fixed 0',-3.26,-.17,False),('R22 b=-3.299 Z=-.217',-3.299,-.217,True)):
        o=fit(b=b,Z=Z,free=free,**a); print('%-22s M %.3f +- %.3f  shift %+.1f +- %.1f  chi2 %.1f'%((t,)+o[:5]))
    print('published: M -5.915 +- 0.022, zp -14 +- 6 (shift = -zp), chi2 68.2; fixed -5.865 +- 0.013, 74.5; R22 -5.903 +- 0.024')
