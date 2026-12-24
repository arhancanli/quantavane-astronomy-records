import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, dl_model as D
print('orbit end',D.ORB.round(3)); t=time.time()
g,dE=D.encounter(495,15,-20,250,170,5e6,10.); lo,o=D.offsets(g,dE); print('sec',round(time.time()-t,1),'loop stars',lo.sum(),'peak kick energy',np.abs(dE).max()/D.KMS**2/225)
print('phi1 phi2  dphi2  ddist_pc dmu1 dmu2 dvr | mu1 mu2 dist')
for k in np.where(lo)[0][::max(1,lo.sum()//28)]: print('%6.2f %5.2f %6.2f %6.0f %6.3f %6.3f %6.2f | %.2f %.2f %.2f'%(g[0][k],g[1][k],o[0][k],o[1][k]*1e3,o[2][k],o[3][k],o[4][k],g[3][k],g[4][k],g[2][k]))
