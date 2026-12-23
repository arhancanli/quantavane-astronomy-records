import csv,os,sys,json,re,math,glob
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); W=os.path.abspath(os.environ.get('WORK','work')); D=W+'/program2/'; sys.path[:0]=[H,W+'/vendor',W+'/vendor/esa_pbc']
from fetch2 import tsv,nm
OPEN=os.path.exists(D+'OPENED')
def off(): return 0. if OPEN else json.load(open(D+'.sealed'))
F=lambda s: float(s) if s not in ('',None,'null','nan') else np.nan
def rows(f): return list(csv.DictReader(open(D+'g/'+f)))
def col(R,k): return np.array([F(r[k]) for r in R])
_o=os.getcwd(); os.chdir(W+'/vendor/esa_pbc'); from calcZ import calcZ; calcZ('A48_CY31'); os.chdir(_o)
from zero_point import zpt; zpt.load_tables()
def cc4(R):   # colour used by ESA's correction
    p=col(R,'pseudocolour'); n=col(R,'nueff'); return np.where(np.isfinite(n),n,p)
def corr4(R):  # corrected DR4 parallax, sealed offset on bright stars
    return col(R,'parallax')-col(R,'z')+np.where(col(R,'gmag')<11.5,off(),0.)
def corr3(R):
    st=col(R,'astrometric_params_solved'); g=col(R,'gmag'); n=np.nan_to_num(col(R,'nueff')); p=np.nan_to_num(col(R,'pseudocolour')); z=np.full(len(R),np.nan)
    ok=np.isin(st,(31,95))&(g>6)&(g<21)&((st==95)|((n>=1.1)&(n<=1.9)))&((st==31)|((p>=1.24)&(p<=1.72)))
    if ok.any(): z[ok]=zpt.get_zpt(g[ok],n[ok],p[ok],col(R,'ecl_lat')[ok],st[ok],_warnings=False)
    return col(R,'parallax')-z
def V(a1,d1,a2,d2,dr=4):
    a1,d1,a2,d2=map(np.radians,(a1,d1,a2,d2)); c=np.sin(d1)*np.sin(d2)+np.cos(d1)*np.cos(d2)*np.cos(a1-a2)
    s=np.sin((d1-d2)/2)**2+np.cos(d1)*np.cos(d2)*np.sin((a1-a2)/2)**2; t=np.degrees(2*np.arcsin(np.sqrt(np.clip(s,0,1))))
    return (.0035**2*np.exp(-t/.5)+.004**2*np.exp(-t/10))*(1 if dr==4 else 3.4)
def pairV(a,d,b,e,dr=4): return V(np.asarray(a)[:,None],np.asarray(d)[:,None],np.asarray(b)[None],np.asarray(e)[None],dr)
def gls(d,C):
    I=np.linalg.inv(C); w=I.sum(0)/I.sum(); m=w@d; r=d-m; return m,I.sum()**-.5,r@I@r,w
