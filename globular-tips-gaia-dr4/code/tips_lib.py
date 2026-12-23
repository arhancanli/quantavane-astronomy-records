"""Shared parts: tables, scale shift, brightening of the tip by axions, omega Centauri formula.
All programs can be started from any folder: python code/NAME.py"""
import os,csv,math,numpy as np
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); DATA=os.path.join(ROOT,'data',''); LOGS=os.path.join(ROOT,'logs',''); FIG=os.path.join(ROOT,'figures','')
rows=lambda f: list(csv.DictReader(open(DATA+f)))
C={c['ngc']:c for c in rows('clusters.csv')}                                   # published values (see README)
def parallaxes(rel='dr4'): return {o['ngc']:(float(o['plx']),float(o['e'])) for o in rows(f'plx_{rel}.csv')}
X=parallaxes()
HOT=('6352','6366','6752')                                                       # left out of the tip sample by Gontcharov et al. (hot flashers)
G27=[n for n in C if C[n]['g26']=='1' and n in X]; G24=[n for n in G27 if n not in HOT]; ALL=list(X)
ISO=('d_g','ed_g'); BV=('d_bv','ed_bv')                                          # isochrone distances; mean distances of Baumgardt and Vasiliev 2021
def shift(ns,z0=0.,ez=3.,loc=5.,key=ISO,X=X):
    """Shift s of the distance moduli (mag, > 0: farther). Parallaxes in microarcsec; z0 +- ez: common offset; loc: local error of each cluster."""
    D=np.array([float(C[n][key[0]]) for n in ns]); E=np.array([float(C[n][key[1]]) for n in ns]); p=np.array([X[n][0] for n in ns])-z0; e=np.array([X[n][1] for n in ns]); m=1e3/D; s=0.
    W=np.linalg.inv(np.diag(e*e+loc**2+(m*E/D)**2)+ez**2)
    for _ in range(8): q=m*10**(-.2*s); J=-.4605*q; v=1/(J@W@J); s+=v*(J@W@(p-q))
    r=p-m*10**(-.2*s); return float(s),float(v**.5),float(r@W@r)
def free_offset(ns,loc=5.,key=ISO):
    """s and the common offset fitted together"""
    D=np.array([float(C[n][key[0]]) for n in ns]); E=np.array([float(C[n][key[1]]) for n in ns]); p=np.array([X[n][0] for n in ns]); e=np.array([X[n][1] for n in ns]); m=1e3/D; W=np.diag(1/(e*e+loc**2+(m*E/D)**2)); s=z=0.
    for _ in range(12): q=m*10**(-.2*s); J=np.c_[-.4605*q,np.ones(len(p))]; V=np.linalg.inv(J.T@W@J); a=V@J.T@W@(p-q-z); s+=a[0]; z+=a[1]
    return float(s),float(V[0,0]**.5),float(z),float(V[1,1]**.5)
def extra_scatter(ns,key,X=X,ez=3.):
    """maximum likelihood scatter from cluster to cluster beyond the known errors (microarcsec)"""
    D=np.array([float(C[n][key[0]]) for n in ns]); E=np.array([float(C[n][key[1]]) for n in ns]); p=np.array([X[n][0] for n in ns]); e=np.array([X[n][1] for n in ns]); m=1e3/D; L=[]; G=np.arange(0,30.01,.05)
    for l in G:
        s=shift(ns,0,ez,l,key,X)[0]; V=np.diag(e*e+l*l+(m*E/D)**2)+ez**2; r=p-m*10**(-.2*s); L.append(r@np.linalg.solve(V,r)+np.linalg.slogdet(V)[1])
    return float(G[int(np.argmin(L))])
# brightening of the tip (mag) for g13 = g_ae/1e-13: Straniero et al. 2020, Table 1, by metallicity [M/H]; Gontcharov et al. 2026, small coupling
G0=np.array([0,.5,1,1.5,2,2.5,3,4,6]); TB={-2.156:[0,.029,.084,.165,.273,.373,.474,.656,.939],-1.156:[0,.024,.072,.148,.237,.328,.419,.585,.870],-.374:[0,.022,.062,.123,.202,.281,.364,.522,.788]}; K0=sorted(TB)
def resp(mh,kind,g):
    if kind=='G26': return .058*np.asarray(g)**2
    return np.array([np.interp(mh,K0,[np.interp(x**1.7,G0**1.7,TB[m]) for m in K0]) for x in np.atleast_1d(g)])
def cr(MI,e,kind='ax',c=.012,cl=.9545,Mth=-4.08):
    """limit of Capozzi and Raffelt 2020 from an I-band tip magnitude MI +- e; c: growth of the theory error with g13 (0.012, Viaux et al. 2013)"""
    x=np.linspace(0,10,20001); d=.25*(np.sqrt(x*x+.93)-np.sqrt(.93)-.17*x**1.5); s=np.sqrt(e*e+.039**2+(.046+c*x)**2); p=np.exp(-.5*((MI-Mth+d)/s)**2)/s; P=np.cumsum(p); return float(np.interp(cl,P/P[-1],x))
