"""The library of extra molecules: NIST vapour spectra + HITRAN line lists (296 K) + DMS from the authors' own figure."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'A')
import numpy as np, os, re, life_core as L
from life_molecules import S
ALIAS={'Methylacrylonitrile':'Methacrylonitrile','Ethyl benzene':'Ethylbenzene','13-Butadiene':'1,3-Butadiene','Propylene-sulfide':'Propylene sulfide','Ethyne':'C2H2','Hydrogen cyanide':'HCN','Carbonyl sulfide':'OCS','Amyl nitrate':'Amyl nitrate'}
LIN=dict(NH3=(['iso45'],17.03),C2H2=(['iso76'],26.04),HCN=(['iso70'],27.03),OCS=(['iso59','iso60'],60.07),H2CO=(['iso64'],30.03),SO2=(['iso42'],64.06),Chloromethane=(['iso73','iso74'],50.49),PH3=(['iso79'],34.0),N2O=(['iso21'],44.01),H2S=(['iso81'],34.08),SO3=(['iso114'],80.06),Ethane=(['iso78'],30.07),Ethylene=(['iso90'],28.05),Methanol=(['iso92'],32.04),Bromomethane=(['iso93'],94.94),Acetonitrile=(['iso95'],41.05),CS2=(['iso131'],76.13),**{'Formic acid':(['iso84'],46.03)})
AT=dict(H=1.008,C=12.011,N=14.007,O=15.999,S=32.06,Cl=35.45,Br=79.904,I=126.9,Si=28.086)
def mass(f): return sum(AT[a]*(int(n) if n else 1) for a,n in re.findall(r'([A-Z][a-z]?)\s*(\d*)',f))
def library(nu,only=None):
    out={}; ix=np.round((nu-820)/.002).astype(int)
    d=np.genfromtxt(L.R+'data/tmpl_DMS.csv',delimiter=','); s=np.interp(nu,d[:,0],d[:,1]); out['Dimethyl sulfide']=(np.maximum(s,3e-3*d[:,1].max()),62.13)
    for n,c in S.items():
        f=L.R+f'data/nist/{c}.jdx'
        if n in out or n in LIN or not os.path.exists(f): continue
        try: s=L.nist(c,nu)
        except Exception as e: print('bad',n,e); continue
        if s is None: continue
        out[n]=(s,mass(L.jcamp(f)[2].get('MOLFORM','C6 H12')))
    for n,(fs,m) in LIN.items():
        g=[L.R+f'data/hitran/{f}.par' for f in fs]; ca=L.R+f'data/xs{L.PLINE}_{n}.npy'
        if not all(os.path.exists(q) and os.path.getsize(q)>1000 for q in g): continue
        out[n]=(np.maximum(L.lbl(g,m,cache=ca)[ix],1e-29).astype(float),m)
    return out
