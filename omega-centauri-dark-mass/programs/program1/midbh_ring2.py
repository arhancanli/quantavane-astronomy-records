import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import numpy as np, midbh_fit as F
o=np.load(F.b+'data/core105.npz')
for P in ('P1','P2'):
    ID,x,y,v,e=F.load(P); r=np.hypot(x,y); k=(r>30)&(r<76); A=np.pi*4876; print(P,'n(3-10) %d n(0-3) %d ring n/arcsec2 %.2f, 62-75 %.5f, >75 %.5f per arcsec2'%(((r>3)&(r<10)).sum(),(r<3).sum(),k.sum()/A,(k&(v>62)&(v<75)).sum()/A,(k&(v>75)).sum()/A),'known stars:',''.join(s if (ID==i).any() else '-' for s,i in zip('ABCDEFG',(532867,475236,1422379,476492,509644,476467,510061))),'err classes',np.histogram(e[k],[0,1.5,3,9])[0]/k.sum())
