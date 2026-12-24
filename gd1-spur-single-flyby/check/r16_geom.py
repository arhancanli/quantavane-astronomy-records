import io,contextlib,glob
with contextlib.redirect_stdout(io.StringIO()):
    from r_mod import *
S=Sun(); o=np.empty((400,6)); w=tog(S,*ORB19); lib.orbit(P(w),P(LOG),.1,400,P(o)); g=fromg(S,o); i=np.argmin(np.abs(g[0]+31.5)); x,v=o[i,:3],o[i,3:]; Ln=np.cross(x,v); Ln/=np.linalg.norm(Ln); a,b=np.radians(g[0][i]),np.radians(g[1][i]); r=S.M@np.array([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]); n=S.M@np.array([-np.sin(b)*np.cos(a),-np.sin(b)*np.sin(a),np.cos(b)]); vh=v/np.linalg.norm(v); e=np.cross(Ln,vh)
print('at -31.5: R %.1f kpc; share of the phi2 direction along the orbit normal %.2f, in the plane across the motion %.2f, along the motion %.2f; line of sight: normal %.2f, in plane across %.2f, along motion %.2f'%(np.linalg.norm(x),n@Ln,n@e,n@vh,r@Ln,r@e,r@vh))
h=1.05*np.pi/180*7700; A=np.array([[n@Ln,n@e],[r@Ln,r@e]]); 
for d in(-15.,250.): z=np.linalg.solve(A,[h,d]); print('height %.0f pc, depth %.0f pc -> out of the orbital plane %.0f pc, in the plane %.0f pc'%(h,d,*z))
# the lane's own family (other program): distance offset against motion offset at -33
nm='T bx by vx vy lm lr tg L hole p0 p1 d2 ddist m1a m1b m1c m2 vr chi m1mean m1_33 Lpic'.split()
for f in ('picture_1','picture_4'):
    F=np.load(L+f'/data/family_{f}.npy'); F=F[len(F)//2:].reshape(-1,F.shape[-1]); s=(F[:,22]>-9)&(np.abs(F[:,13])<600); X,Y=F[s,13],F[s,21]; p=np.polyfit(X,Y,1); q=Y-np.polyval(p,X); k=np.abs(q)<4*q.std(); p=np.polyfit(X[k],Y[k],1); q=(Y-np.polyval(p,X))[k]; print("lane's family",f,'n',s.sum(),'along = %+.3f %+.3f per 100 pc, scatter %.3f'%(p[1],p[0]*100,q.std()),'-> +0.007 +- 0.027 +- 0.015 means %.0f +- %.0f pc'%((.007-p[1])/p[0],np.sqrt(.027**2+.015**2+q.std()**2)/p[0]))
