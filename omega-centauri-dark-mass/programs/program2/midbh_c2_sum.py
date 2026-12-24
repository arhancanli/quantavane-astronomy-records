import sys,os,glob; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np; from scipy.interpolate import RegularGridInterpolator as RI; from midbh_c2_life import trh
O=os.path.dirname(os.path.abspath(__file__))+'/../out/'
print('variant | M99 (two-sided 6.63) | half-mass radius 99 (5.41), 99.9 (9.55) | cost of rh>=0.1 pc | least mass within 0.03 pc and within 0.05 pc, 99 | longest life in the 99 region for 1.4, 5, 20 suns (Myr) | cost of life >=100 Myr, >=1000 Myr for 20-sun holes; for 1.4')
for nm in ('base','pm','base_mono','acc','noCv','accnoCv','noC','noA','eject','cAvdM','cHB','cH24','cGold','accHB','all10','flat','base_jaffe','acc_jaffe','noA_jaffe'):
    p=O+'fit_%s.npz'%nm
    if not os.path.exists(p): continue
    z=np.load(p); L=z['L']; P=2*(L.max()-L.max(0)); h=1. if 'jaffe' in nm else 1.305; lm=np.log(z['Ms']); la=np.log(z['As']*h); f=RI((lm,la),P); x=np.linspace(lm[0],lm[-1],400); y=np.linspace(np.log(.005),la[-1],400); X,Y=np.meshgrid(x,y,indexing='ij'); D=f((X,Y)); M,rh=np.exp(X),np.exp(Y); D=D-0*D.min()
    enc=lambda r: M*r/(r+rh) if 'jaffe' in nm else M*r**3/(r*r+(rh/1.305)**2)**1.5
    q=D<6.63; o=D<5.41; T={m:300*trh(M,rh,m) for m in (1.4,5,20)}; c=lambda m,t: D[T[m]>=t].min() if (T[m]>=t).any() else np.inf
    print('%-10s %5.0f-%5.0f best %5.0f | %.3f %.3f | %.0f | %5.0f %5.0f | %s | %.0f %.0f ; %.0f %.0f'%(nm,M[q].min(),M[q].max(),z['Ms'][P.min(1).argmin()],rh[o].max(),rh[D<9.55].max(),D[rh>=.1].min(),enc(.03)[q].min(),enc(.05)[q].min(),' '.join('%.0f'%T[m][o].max() for m in T),c(20,100),c(20,1000),c(1.4,100),c(1.4,1000)))
