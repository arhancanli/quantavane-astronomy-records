"""S02 stands 28 arcsec from S06: fit it again with S06 free per visit; list the close Gaia neighbours of both"""
import sys; sys.path.insert(0,'./code')
import numpy as np,json
from wise_fit import Band,S,H
for b in (1,2):
    s=Band(b); z=np.load(S+'ser_w%d.npz'%b); o=s.fit(1,freej=(s.ids[5],)); F=o['F']/s.scale/z['zp']; E=z['E'][1]; med=np.median(F); a=(F-med)/E
    q=z['yr']<2012; l=np.arange(20,24); w=lambda j:(np.sum(F[j]/E[j]**2)/np.sum(E[j]**-2.),np.sum(E[j]**-2.)**-.5); m0,m1=w(q),w(l); f,g=np.arange(24)%2==0,np.arange(24)%2==1; sea=np.where(f,np.median(F[f]),np.median(F[g]))
    print('W%d S02 with S06 free: median %.2f step %.1f sigma, max|z| %.1f; after taking out the February/August difference (%.2f mJy): max|z| %.1f, step %.1f'%(b,med,(m1[0]-m0[0])/np.hypot(m0[1],m1[1]),np.abs(a).max(),np.median(F[f])-np.median(F[g]),np.abs((F-sea)/E).max(),(w(l)[0]-w(q)[0])/np.hypot(m0[1],m1[1])))
    for k in (1,5):
        i=s.ids[k]; d=(s.X-s.X[i])*3600; r=np.hypot(*d.T); n=np.argsort(r)[1:7]; o=s.fit(k); print('  S%02d neighbours (sep, E, N, fitted mJy):'%(k+1),'; '.join('%.2f %.1f %.1f %.2f'%(r[j],d[j,0],d[j,1],o['nb'].get(j,np.nan)/s.scale) for j in n))
