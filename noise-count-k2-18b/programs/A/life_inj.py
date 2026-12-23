"""Injection of DMS at K2-18 b and the number of further visits needed. life_inj.py K"""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L
from life_lib import library
from life_run import rho
K=int(sys.argv[1]); pl='K2-18b'; P=L.Planet(pl); lib=library(P.nu); a,b=L.load(pl,'JExoRES'),L.load(pl,'JexoPipe'); r=rho(pl); sg,mw=lib['Dimethyl sulfide']
# truth: 250 K, CH4 1 percent, CO2 0.05 percent by volume (near infrared), no cloud above 0.1 bar, DMS by volume as listed
T=L.Planet(pl,N=8); T.T[:]=250.; T.lPc[:]=np.log(.1); T.phi[:]=0.; X=np.array([.01,5e-4])
def truth(x):
    mu=2.304*(1-X.sum()-x)+16.04*X[0]+44*X[1]+mw*x; T.wb[:]=X*np.array([16.04,44.])/mu; T.wX[:]=x*mw/mu; m,sl,ok=T.depth(sg,mw); return m[0]
pb=P.depth(); px=P.depth(sg,mw); rng=np.random.default_rng(5); mean=np.average(a[:,2],weights=1/a[:,3]**2); c=np.sqrt(r)
def lnb(x,n,boost=1.):
    t=truth(x); t0=truth(0.); t=t0+boost*(t-t0); t=t-np.average(t,weights=1/a[:,3]**2)+mean; z=rng.standard_normal((3,K,len(a))); o=[]
    for i,s in enumerate((a,b)):
        e=s[:,3]/np.sqrt(n); D=t+(c*z[0]+np.sqrt(1-r)*z[1+i])*e; o.append(L.lnZ(D,L.pre(px,e))-L.lnZ(D,L.pre(pb,e)))
    return np.min(o,0)
import itertools
def setT(T0): T.T[:]=T0
for T0 in (250,350,420):
    setT(T0); print('--- atmosphere at %d K, CH4 1 percent, CO2 0.05 percent, DMS 5e-4 by volume; DMS signal peak to trough %.0f ppm; without DMS in brackets'%(T0,np.ptp(truth(5e-4)-truth(0.))),flush=True)
    for n in (1,2,3,4,6,8,12):
        B=lnb(5e-4,n); Z=lnb(0.,n); print('visits %2d (%.0f h) | ln B>=2 in both: %.3f (%.4f) | >=5: %.3f (%.4f) | median %.1f (%.1f)'%(n,n*5.85,(B>=2).mean(),(Z>=2).mean(),(B>=5).mean(),(Z>=5).mean(),np.median(B),np.median(Z)),flush=True)
