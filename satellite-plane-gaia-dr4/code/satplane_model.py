"""models and samples of program 1"""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/satplane_model.py
import json
import numpy as np
from satplane_lib import *
SYS3=0.023
S=json.load(open('data/sample_dr3.json'))
for d in S:   # no radial velocity yet: zero velocity in the Galactic rest frame +- 120 km/s; used only beyond 60 kpc, where the pole hardly depends on it
    d['vprior']=False
    if d['v']!=d['v'] and d['grp']=='faint' and d['dgc']>60: d['v']=float(-(VSUN@basis(d['ra'],d['dec'])[0])); d['ev']=120.; d['vprior']=True
def sample(groups=('classical','faint'),dmax=300):
    return [d for d in S if d['grp'] in groups and d['dgc']<=dmax and d['pmra']==d['pmra'] and d['v']==d['v']]
n0=unit(*NPL)
FG=np.linspace(0,1,41)[:-1]; KG=np.geomspace(2,100,18); CG=np.linspace(0,1,21)
def cov(e1,e2,r): return np.array([[e1*e1,r*e1*e2],[r*e1*e2,e2*e2]])
def cov3(d): return cov(d['epmra'],d['epmdec'],d['rho'])+np.eye(2)*SYS3**2
def draw(rng,d,m,C,N):
    p=rng.multivariate_normal(m,C,N); D=np.maximum(rng.normal(d['D'],max(d['eD'],1e-3),N),1); v=rng.normal(d['v'],d['ev'] if d['ev']==d['ev'] else 2.,N)
    return p,D,v
def geo(d,p,D,v,n=n0):
    X,V=gal(d['ra'],d['dec'],D,p[:,0],p[:,1],v); L=poles(X,V); rh=X/np.linalg.norm(X,axis=1)[:,None]
    return L@n,np.sqrt(np.maximum(1-(rh@n)**2,0)),vtan(X,V)[0]
def Epm(cosq,vt,st):
    w=np.exp(-vt**2/2/st**2); W=w.sum()
    if W<=0: w=np.ones_like(vt);W=w.sum()
    e=np.exp(KG[:,None]*(cosq-1)),np.exp(KG[:,None]*(-cosq-1)); return (e[0]*w).sum(1)/W,(e[1]*w).sum(1)/W,W/len(vt)/st**2
AK=2*KG/(1-np.exp(-2*KG))
def lnBF(Ep,Em,s):
    """grid (f,k,c) of ln p(data|plane)/p(data|isotropic), conditional on position"""
    f=FG[:,None,None]; A=AK[None,:,None]; c=CG[None,None,:]
    num=f*A*(c*Ep[None,:,None]+(1-c)*Em[None,:,None])+1-f
    den=f*A*(np.exp(KG*(s-1))*i0e(KG*s))[None,:,None]+1-f
    return np.log(num/den)
def evalset(L,M,C,st,rng,N=4000,n=n0):
    """L satellites, M list of mean pm, C list of covariances -> stack of lnBF grids + info"""
    G=[];info=[]
    for d,m,c in zip(L,M,C):
        p,D,v=draw(rng,d,m,c,N); cq,s,vt=geo(d,p,D,v,n); Ep,Em,_=Epm(cq,vt,st); sm=float(np.median(s)); G.append(lnBF(Ep,Em,sm))
        w=np.exp(-vt**2/2/st**2); w/=w.sum(); a=np.degrees(np.arccos(np.clip(np.abs(cq),0,1)))
        info.append(dict(key=d['key'],grp=d['grp'],co=float((w*(cq>=.8)).sum()),ct=float((w*(cq<=-.8)).sum()),ang=float(np.sum(w*np.degrees(np.arccos(np.clip(cq,-1,1))))),smin=float(np.degrees(np.arccos(sm))),vt=float((w*vt).sum())))
    return np.array(G),info
def lse(x): m=x.max(); return m+np.log(np.exp(x-m).sum())
PRI=np.zeros((len(FG),len(KG),len(CG)))-np.log(len(FG)*len(KG)*len(CG))
def coneprob(s,cc=.8):
    """share of the great circle of possible poles inside one cone of 36.87 deg around +n"""
    return 0. if s<=cc else float(np.arccos(cc/s)/np.pi)
