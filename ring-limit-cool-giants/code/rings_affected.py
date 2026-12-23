import sys,os,glob; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,json,ringfit as F,ringlib as R
from scipy.interpolate import CubicSpline
bad=[]
for f in sorted(glob.glob('data/s2v2/*.npz')):
    z=dict(np.load(f,allow_pickle=True)); i=str(z['id']); s=json.load(open(f'data/s1v2/{i}.json')); T,W,P=s['T14'],s['W'],s['P']; xo=np.unique(np.r_[-W-.3,-W-.03,np.linspace(-.72*T,-.24*T,72),np.linspace(-.24*T,.24*T,34),np.linspace(.24*T,.72*T,72),W+.03,W+.3]); xf=np.linspace(-W,W,3001); e=float(z['beta'])*np.exp(2*s['p'][0])/max(s['sn'],1)*np.sqrt(max(T/max(4/1440,T/90),1)); a,b=np.unravel_index(np.argmin(z['d']),z['d'].shape); N,sc=F.geo(R.SATURN,F.QS[a],F.DS[b]); w=0
    for p,n_,k in ((s['p'],R.PL,1.),(z['p'],R.PL,1.),(z['PG'][a,b],N,sc)):
        m=lambda x: 1-R.raw(*R.path(x,P,p[1],p[2]),np.exp(p[0])/k,p[3],p[4],n_)
        w=max(w,np.max(np.abs(CubicSpline(xo,m(xo))(xf)-m(xf)))/e)
    if w>.05: bad.append(i); print(i,str(z['kind']),'worst error %.2f sigma of a bin'%w,'lnB %.1f'%float(z['lnB']))
open('data/affected.txt','w').write(' '.join(bad)); print(len(bad),'of',len(glob.glob('data/s2v2/*.npz')))
