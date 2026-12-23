"""C4 planets without a claim; C6 mean of B = 1 for spectra drawn from the baseline prior."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L
from life_lib import library
L.PL.update({'GJ1214b':dict(R=2.73,M=8.41,S=.22,base=['CO2'],T=(200,1500)),'L168-9b':dict(R=1.39,M=4.07,S=.60,base=['CO2'],T=(200,1500)),'GJ367b':dict(R=.68,M=.63,S=.46,base=['CO2'],T=(500,3000))})
if 'C4' in sys.argv:
    for pl,(pub,pm) in {'GJ1214b':('C2H4 1.6, cyclopentane 1.5',1.6),'L168-9b':('SOF2 1.0, CCl2S 0.9',1.0),'GJ367b':('toluene 0.7',.7)}.items():
        d=np.genfromtxt(L.R+f'data/spec_{pl}_one.csv',delimiter=',',skip_header=1); P=L.Planet(pl,bins=d); u=np.log10(P.wb); P.wb=10**(u*3/11); P.wX=10**(-11+(np.log10(P.wX)+11)*10/11)
        lib=library(P.nu); z=L.lnZ(d[None,:,2],L.pre(P.depth(),d[:,3]))[0]; r=sorted([(L.lnZ(d[None,:,2],L.pre(P.depth(*v),d[:,3]))[0]-z,n) for n,v in lib.items()],reverse=True)
        print('C4',pl,'molecules',len(lib),'above 2:',sum(q[0]>=2 for q in r),'top',[(n,round(float(x),1)) for x,n in r[:4]],'| published top:',pub)
if 'C6' in sys.argv:
    P=L.Planet('TOI-270d'); a=L.load('TOI-270d','JExoRES'); lib=library(P.nu); m,sl,ok=P.depth(); rng=np.random.default_rng(11); K=3000
    Q=L.Planet('TOI-270d',seed=99); mq,sq,oq=Q.depth(); i=rng.choice(np.where(oq)[0],K); D=mq[i]+sq[i][:,None]*(np.log(10)*(-6+7*rng.random(K)))[:,None]+rng.standard_normal((K,len(a)))*a[:,3]
    z=L.lnZ(D,L.pre((m,sl,ok),a[:,3])); o=[]
    for n in ['Dimethyl sulfide','Isobutene','Propene','Pentane','Dimethyl disulfide','NH3','SO2','Benzene']:
        if n in lib: B=np.exp(L.lnZ(D,L.pre(P.depth(*lib[n]),a[:,3]))-z); o.append(B.mean()); print('C6',n,'mean B %.3f +- %.3f'%(B.mean(),B.std()/np.sqrt(K)),'P(lnB>=2) %.4f'%(B>=np.exp(2)).mean())
    print('C6 mean over molecules %.3f'%np.mean(o))
