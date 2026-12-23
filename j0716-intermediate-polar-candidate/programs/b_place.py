"""Program B, step 3: where on the picture does the 47.9 min wave sit? Needs the 13 x 13 pixel stamps (python b_stamps.py makes them, about 45 MB).
For each sector the amplitude of the wave is measured in every pixel, a star image is fitted to that map, and its centre is compared with the star and with every Gaia neighbour. Also the amplitude in plain sums of 3 x 3 and 5 x 5 pixels.
Writes results/b_place.json. usage: python b_place.py"""
import json,os,sys,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import b_tools as A
from astropy.wcs import WCS; from astropy.io import fits; from scipy.optimize import least_squares; from scipy.ndimage import uniform_filter1d
f0,n2=30.063216,13.2024; tau=A.tau; O={}; NB=[l.split(',') for l in open(A.D+'neighbours.csv').read().split('\n')[1:] if l]
if not os.path.exists(A.S+'j0716_s110.npz'): sys.exit('the cut-outs are missing: run python programs/b_stamps.py first (about 80 MB)')
for s in (7,33,34,61,87,88,109,110):
    z=A.load(A.S+'j0716_s%03d.npz'%s); F=z['F'].astype('f8'); n=F.shape[1]; t=z['t']; dt=float(z['dt']); ok=np.isfinite(t)&(np.abs(F).sum((1,2))>0); k=int(.4/dt)|1; X=F[ok]; X=X-uniform_filter1d(X,k,axis=0,mode='nearest'); tt=t[ok]; good=np.abs(X).max((1,2)); good=good<4*np.median(good); X,tt=X[good],tt[good]
    q=np.loadtxt(A.D+'curve_b_s%03d.csv'%s,delimiter=',',skiprows=1).T; out={}
    for nm,f in (('clock',f0),('second',n2)):
        c,_,_=A.lin(q[0],q[1],[f0,n2],q[2]); u=c[1:3] if nm=='clock' else c[3:5]; u=u/np.hypot(*u); T=np.cos(tau*f*tt)*u[0]+np.sin(tau*f*tt)*u[1]; sm=np.sinc(f*dt); M=np.tensordot(T,X,(0,0))/(T@T)/sm; er=np.median(X.std(0))/np.sqrt(T@T)/sm
        Y,Xx=np.mgrid[:n,:n]; cx,cy=float(z['x']),float(z['y']); mm=np.hypot(Xx-cx,Y-cy)<3; fun=lambda p:((p[0]*A.prf(n,cx+p[1],cy+p[2],p[3])+p[4]-M)/er)[mm]; b=least_squares(fun,[M.max()*4,0,0,.8,0],bounds=([-99,-2.5,-2.5,.4,-9],[99,2.5,2.5,2,9])); C=np.linalg.pinv(b.jac.T@b.jac)*max(1,2*b.cost/(mm.sum()-5)); w=WCS(fits.Header.fromstring(str(z['hdr']))); nb=[]
        for l in NB:
            if float(l[7])<1: continue
            x,y=w.all_world2pix(float(l[1]),float(l[2]),0); nb.append((float(np.hypot((x-z['x0']-cx-b.x[1])/np.sqrt(C[1,1]),(y-z['y0']-cy-b.x[2])/np.sqrt(C[2,2]))),l[0],float(l[3]),float(l[7]),float(np.hypot(x-z['x0']-cx,y-z['y0']-cy))))
        i,j=int(round(cy)),int(round(cx)); bg=np.median(M[np.hypot(Xx-cx,Y-cy)>4.5]); ap=[float((M[i-h:i+h+1,j-h:j+h+1]-bg).sum()) for h in (1,2)]
        out[nm]=dict(total=float(b.x[0]),e_total=float(np.sqrt(C[0,0])),off_pixel=float(np.hypot(b.x[1],b.x[2])),off_arcsec=float(21*np.hypot(b.x[1],b.x[2])),width=float(b.x[3]),sum3=ap[0],sum5=ap[1],nearest_star_sigma=[x for x in nb if abs(x[3]-9.396)<.1][0][0],g16_star_sigma=[x for x in nb if abs(x[3]-14.10)<.02][0][0])
    O[s]=out; print(s,{k:{a:round(v,2) for a,v in o.items()} for k,o in out.items()},flush=True)
json.dump(O,open(os.path.join(A.H,'..','results','b_place.json'),'w'),indent=1); print('RESULT b_place',len(O))
