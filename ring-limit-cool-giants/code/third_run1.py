import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from third_size import *
S=A.S; y,se=yz(S); X=dm(S); q=dirs(); D=gain(q,SAT); print('N',len(S),'mean ln gain %.3f'%D.mean())
B=post(y,X,se,D); out('1 Saturn copy, tilt>20 isotropic',B); ch=np.linalg.lstsq(X,y,rcond=None)[0]; print('   plain least squares',np.round(ch,3),'rms %.3f'%np.std(y-X@ch),'robust %.3f'%(1.4826*np.median(abs(y-X@ch-np.median(y-X@ch)))))
# circularity: relation from planets whose tilt tides have removed (P 1-10 d, same cuts)
C=A.C; yc,sc=yz(C); Xc=dm(C); cc=np.linalg.lstsq(Xc,yc,rcond=None)[0]; print('   control planets P 1-10 d',len(C),'fit',np.round(cc,3),'rms %.3f'%np.std(yc-Xc@cc),'| cool sample against the control relation: mean %.3f rms %.3f'%((y-X@cc).mean(),(y-X@cc).std()))
out('2 relation from 52 control + 60 cool planets, control cannot have rings',post(np.r_[y,yc],np.r_[X,Xc],np.r_[se,sc],D,elig=np.r_[np.ones(len(S),bool),np.zeros(len(C),bool)]))
# control only gives the relation: prior from it, mean and covariance (diagonal in rotated basis is not needed: use broad 2 x errors)
V=np.linalg.inv(Xc.T@(Xc/(np.std(yc-Xc@cc)**2)[...,None] if False else Xc/np.std(yc-Xc@cc)**2)); print('   control errors',np.round(np.sqrt(np.diag(V)),3))
off=np.c_[X]; out('3 relation of the control held fixed, only a common offset (sd 0.05) and width free',post(y-X@cc,np.ones((len(y),1)),se,D,cp=(np.zeros(1),np.array([.05]))))
# Thorngren 2019 published: R=0.96+0.21 x-0.20 x^2 (x = log10 M)
xm=np.log10([p['M'] for p in S]); th=np.log(.96+.21*xm-.20*xm**2); print('   against Thorngren+2019: mean %.3f rms %.3f, largest'%((y-th).mean(),(y-th).std()),[(S[i]['name'],round((y-th)[i],2)) for i in np.argsort(th-y)[:4]])
out('4 Thorngren 2019 relation, offset sd 0.05, width free',post(y-th,np.ones((len(y),1)),se,D,cp=(np.zeros(1),np.array([.05]))))
out('4b same, no offset',post(y-th,np.ones((len(y),1)),se,D,cp=(np.zeros(1),np.array([.002]))))
# age and metals
ok=lambda v:v==v
i=[k for k,p in enumerate(S) if ok(p['age']) and ok(p['feh']) and p['age']>0]; Z=np.c_[X[i],np.log([S[k]['age'] for k in i]),[S[k]['feh'] for k in i]]; c=np.linalg.lstsq(Z,y[i],rcond=None)[0]; r=y[i]-Z@c; cv=np.sqrt(np.diag(np.linalg.inv(Z.T@Z))*r.var()*len(r)/(len(r)-6)); print('   with ln age and [Fe/H], n',len(i),'coefs',np.round(c,3),'+-',np.round(cv,3)); out('5 age and metal terms added',post(y[i],Z,se[i],D))
m=np.array([p['F'] for p in S]); out('6 irradiation below 20 Earths (n=%d)'%(m<20).sum(),post(y[m<20],X[m<20][:,:3],se[m<20],D))
lo=(y-X@ch)>-.2; out('7 four small planets removed (n=%d)'%lo.sum(),post(y[lo],X[lo],se[lo],D))
se4=np.maximum(se,.05); out('8 radius errors at least 5 percent',post(y,X,se4,D))
g=np.array([not p['name'].startswith(('Kepler','K2','KOI')) for p in S]); out('9 without Kepler and K2 (n=%d)'%g.sum(),post(y[g],X[g],se[g],D)); 
r9=out('9b Kepler and K2 alone, free relation (n=%d)'%(~g).sum(),post(y[~g],X[~g],se[~g],D)); out('9c Kepler and K2 alone + control planets',post(np.r_[y[~g],yc],np.r_[X[~g],Xc],np.r_[se[~g],sc],D,elig=np.r_[np.ones((~g).sum(),bool),np.zeros(len(C),bool)]))
P=np.array([p['P'] for p in S])
for p0 in (30,50,100): k=P>p0; out('10 P > %d d with control planets (n=%d)'%(p0,k.sum()),post(np.r_[y[k],yc],np.r_[X[k],Xc],np.r_[se[k],sc],D,elig=np.r_[np.ones(k.sum(),bool),np.zeros(len(C),bool)]))
# tilt assumption
for lo_,hi_,t in ((26.7,26.7,"tilt exactly Saturn's 26.7 deg, azimuth random"),(20,45,'tilt 20-45 deg'),(45,90,'tilt 45-90 deg'),(0,90,'all directions'),(10,10,'tilt 10 deg')):
    d=gain(dirs(60,lo_,hi_),SAT); out('11 %s (mean ln gain %.2f)'%(t,d.mean()),post(y,X,se,d))
# ring size and opacity
print('12 table: 95 percent limit; ring from 1.24 planet radii (1.3: from 1.0), share of light blocked constant (0.3 0.5 1.0) | same numbers as face-on values, slanted view blocks more')
for ro in (1.3,1.5,1.6,1.75,2.0,2.3,2.7):
    ri=1.0 if ro<1.4 else 1.24; print('   outer %.2f'%ro,' '.join('%.3f'%post(y,X,se,gain(q,op=o,ri=ri,ro=ro),n=2500)['u95'] for o in (.3,.5,1.)),'|',' '.join('%.3f'%post(y,X,se,gain(q,op=o,ri=ri,ro=ro,slant=True),n=2500)['u95'] for o in (.3,.5)),' mean gain at 1.0: %.3f'%gain(q,op=1.,ri=ri,ro=ro).mean(),flush=True)
np.savez(H+'/../data/posterior_run1.npz',ff=ff,p=B['p']); print('RESULT run1 done')
