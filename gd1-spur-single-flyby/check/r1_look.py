import numpy as np; from r_common import *
D=np.genfromtxt(L+'/data/tpw_strip.txt'); ids=[l.split()[0] for l in open(L+'/data/tpw_strip.txt')]; p1,p2,g,r,m1,m2,e1,e2,P=D[:,1:].T
print('rows',len(ids),'mu1 range',m1.min().round(2),m1.max().round(2),'mu2',m2.min().round(2),m2.max().round(2),'err max',e1.max(),e2.max())
T=np.load(L+'/data/track_dr3.npz'); d=p2-np.polyval(T['c'],p1); D1=m1-np.polyval(T['t1'],p1); D2=m2-np.polyval(T['t2'],p1); print('track at -36,-33,-30,-27: phi2',np.polyval(T['c'],[-36,-33,-30,-27]).round(2),'mu1',np.polyval(T['t1'],[-36,-33,-30,-27]).round(2),'mu2',np.polyval(T['t2'],[-36,-33,-30,-27]).round(2))
mid=np.interp(p1,[-37,-35.,-33.,-31.,-29.,-27.],[.4,.5,.75,1.05,1.25,1.4]); s=(p1>-37)&(p1<-26); 
box=s&(d>.1)&(d<2.0); off=s&(((d>2.2)&(d<4.1))|((d<-1.2)&(d>-3.1))); print('spur region 0.1..2.0:',box.sum(),' off strips',off.sum())
k=(P>.6)&(np.abs(d)<.6)&(p1>-32)&(p1<-20); print('stream width at -32..-20, stars',k.sum(),'median d %.3f  mad-sigma %.3f'%(np.median(d[k]),1.48*np.median(np.abs(d[k]-np.median(d[k])))))
k=(np.abs(D1)<.5)&(np.abs(D2)<.4)&(p1>-32)&(p1<-20); h=np.histogram(d[k],np.arange(-1,2.21,.1)); print('profile across, -32..-20:',h[0])
k=(np.abs(D1)<.5)&(np.abs(D2)<.4)&(p1>-37)&(p1<-32); h=np.histogram(d[k],np.arange(-1,2.21,.1)); print('profile across, -37..-32:',h[0])
open(C+'/ids.txt','w').write('\n'.join(ids[i] for i in np.where((box|off))[0]))
