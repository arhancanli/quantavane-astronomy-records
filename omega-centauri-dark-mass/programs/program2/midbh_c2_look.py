import numpy as np; import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from midbh_c2_data import *
print('P1 R<10 %d, 3-10 %d, 0-3 %d'%((P1&(r<10)).sum(),(P1&(r>=3)&(r<10)).sum(),(P1&(r<3)).sum()))
ann=[(0,1),(1,3),(3,10),(10,20),(20,30),(30,45),(45,60),(60,76)]
for lo,hi in ann:
    k=P1&(r>=lo)&(r<hi); A=np.pi*(hi**2-lo**2); print('R %2d-%2d n %6d area %7.0f v>62 %3d  v>66 %3d v>75 %3d (per arcsec2 %.4f) v>90 %3d per star %.5f'%(lo,hi,k.sum(),A,(k&(v>62)).sum(),(k&(v>66)).sum(),(k&(v>75)).sum(),(k&(v>75)).sum()/A,(k&(v>90)).sum(),(k&(v>75)).sum()/max(k.sum(),1)))
print('all P1 stars R<10 with v>60:')
for j in np.where(P1&(r<10)&(v>60))[0]: print('  ID %d R %.2f v %.1f +- %.1f m %.2f dc %.1f'%(o['ID'][j],r[j],v[j],e[j],m[j],dc[j]))
allr=np.isfinite(v)&(r<3); print('ALL catalogue stars R<3: %d ; v>62: %d ; v>62 and err<0.4 mas: %d'%(allr.sum(),(allr&(v>62)).sum(),(allr&(v>62)&(et<.4)).sum()))
for j in np.where(allr&(v>62)&(et<.4))[0]: print('  ID %d R %.2f v %.1f +- %.1f m %.2f dc %.1f P1 %d fails: %s'%(o['ID'][j],r[j],v[j],e[j],m[j],dc[j],P1[j],[n for n in q if not q[n][j]]))
# pass fraction by speed at 0-10 and 10-30 arcsec
for lo,hi in ((0,3),(3,10),(10,30)):
    for a,bb in ((18,20),(20,21),(21,22),(22,23),(23,24)):
        k=(r>=lo)&(r<hi)&(m>=a)&(m<bb); print('R %d-%d mag %d-%d n %5d pass %.2f | v<30 %.2f v 30-50 %.2f v 50-62 %.2f'%(lo,hi,a,bb,k.sum(),P1[k].mean(),P1[k&(v<30)].mean(),P1[k&(v>=30)&(v<50)].mean(),P1[k&(v>=50)&(v<62)].mean()))
