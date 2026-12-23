"""Short stand-alone check: from data/cepheids_hst.csv, the covariance table and the three public SH0ES 2022 matrices to M, the parallax shift and H0. Needs numpy, scipy, astropy.
usage: python h0_from_tables.py FOLDER_WITH_THE_THREE_FITS_FILES [prior_centre_uas prior_sigma_uas]     default prior: +0.1 +- 5.1 (cluster giants, 5 uas systematic)"""
import sys,os,csv,math,numpy as np
from scipy.linalg import cho_factor,cho_solve
from astropy.io import fits
A=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data',''); R=list(csv.DictReader(open(A+'cepheids_hst.csv'))); c=lambda k:np.array([float(r[k]) for r in R])
cov=lambda k:np.array([[float(x) for x in l] for l in list(csv.reader(open(A+f'cepheids_hst_cov_dr{k}.csv')))[1:]])
def fit(dr,d0,s0,b=-3.299,Z=-.217,sint=.06):
    p,e=c(f'plx_dr{dr}_corr_uas'),1.1*c(f'e_plx_dr{dr}_uas'); K=cov(dr); m,sm,lp,fe=c('mW_H'),c('e_mW_H'),c('logP'),c('Fe_H'); M=-5.9; h=.2*math.log(10)
    ph=lambda M:1e6*10**(-.2*(m-M-b*(lp-1)-Z*fe+5))
    for _ in range(40):                      # Gauss-Newton with the weights fixed at the photometric parallax of the last step
        f=ph(M); V=K+np.diag(e**2+(h*f)**2*(sm**2+sint**2)); I=np.linalg.inv(V); D=np.c_[h*f,np.ones(len(p))]; Q=D.T@I@D; Q[1,1]+=s0**-2; g=D.T@I@(p-f); g[1]+=d0*s0**-2; x=np.linalg.solve(Q,g); M+=x[0]
        if abs(x[0])<1e-9: break
    q=p-ph(M)-x[1]; chi=q@I@q+((x[1]-d0)/s0)**2; s=max(1,math.sqrt(chi/(len(p)-2))); E=np.sqrt(np.diag(np.linalg.inv(Q))); return M,E[0]*s,x[1],E[1]*s,chi,s
def ladder(F,row,sig,mw=False):
    g=lambda k:fits.getdata(os.path.join(F,k)).astype(float); y=g('ally_shoes_ceph_topantheonwt6.0_112221.fits').ravel(); L=g('alll_shoes_ceph_topantheonwt6.0_112221.fits'); C=g('allc_shoes_ceph_topantheonwt6.0_112221.fits' if os.path.exists(os.path.join(F,'allc_shoes_ceph_topantheonwt6.0_112221.fits')) else 'allc.fits'); L=L.T if L.shape[0]!=len(y) else L
    y[3208]=row; C[3208,3208]=sig**2                      # row 3208: the Gaia luminosity of the Milky Way Cepheids, published as -5.9034 +- 0.0250
    if mw: C[3213,3213]=C[3214,3214]=100.                 # rows 3213, 3214: distances of NGC 4258 and the LMC, switched off
    k=cho_factor(C,lower=True,overwrite_a=True); X=cho_solve(k,np.c_[L,y]); P=np.linalg.inv(L.T@X[:,:-1]); q=P@(L.T@X[:,-1]); H=10**(q[-1]/5); return H,H*math.log(10)/5*P[-1,-1]**.5
if __name__=='__main__':
    d0,s0=(float(sys.argv[2]),float(sys.argv[3])) if len(sys.argv)>3 else (.1,math.hypot(.8,5)); m3=fit(3,0.,10.)
    for lab,m,extra in (('DR3 (prior 0 +- 10)',m3,None),('DR4',fit(4,d0,s0),.01)):
        row=-5.9034+m[0]-m3[0]; sg=math.hypot(m[1],.01) if extra else m[1]; a=ladder(sys.argv[1],row,sg); w=ladder(sys.argv[1],row,sg,True)
        print(f'{lab:20s} M {m[0]:.3f} +- {m[1]:.3f} shift {m[2]:+.1f} +- {m[3]:.1f} chi2 {m[4]:.1f} | H0 three anchors {a[0]:.2f} +- {a[1]:.2f} | Milky Way alone {w[0]:.2f} +- {w[1]:.2f}')
