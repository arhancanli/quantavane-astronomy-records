"""Orbit of GD-1 in a modern Galaxy (disc + bulge + flattened logarithmic halo; Sun 8.122 kpc, 20.8 pc, 12.9/245.6/7.78 km/s), fitted to the main stream: DR4 motions of Palau+ members, DESI velocities and distances of Jarvis+."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,csv; from scipy.optimize import least_squares; from astropy.table import Table; from gal2 import *; from dl_common import sky,pm
R={}
for r in csv.DictReader(open(H+'/data/dr4_palau.csv')):
    k=r['dr3_source_id']
    if r['pmra'] and (k not in R or float(r['angular_distance'])<float(R[k]['angular_distance'])): R[k]=r
g=lambda c:np.array([float(r[c]) for r in R.values()]); p1,p2=sky(g('ra'),g('dec')); m1,m2,v1,v2,_=pm(g('ra'),g('dec'),g('pmra'),g('pmdec'),g('pmra_error'),g('pmdec_error'),g('pmra_pmdec_corr'))
T=Table.read(H+'/data/jarvis/x/Table7_all.fits'); q1,V,E,PT=[np.array(T[c],float) for c in('phi1','V_LOS','V_ERR','P_THIN')]; D=Table.read(H+'/data/jarvis/x/Table1.fits'); d1,dm=np.array(D['phi1'],float),np.array(D['m-M'],float)
B=[]
def bins(x,y,s,lo,hi,step,floor,tag):
    for a in np.arange(lo,hi,step):
        k=(x>=a)&(x<a+step)
        if k.sum()<5: continue
        z=y[k]; xx=x[k]; c=np.polyfit(xx-xx.mean(),z,1) if k.sum()>12 else [0,np.median(z)]; r=z-np.polyval(c,xx-xx.mean()); w=1/(s[k]**2+floor**2); j=np.abs(r-np.median(r))<3*1.5*np.median(np.abs(r-np.median(r)))+1e-9; m=(w*r)[j].sum()/w[j].sum(); B.append((tag,xx.mean(),np.polyval(c,0)+m,max(w[j].sum()**-.5,floor/4)))
bins(p1,p2,0*p2,-86,14,5,.2,1); bins(p1,m1,np.sqrt(v1),-86,14,5,.1,3); bins(p1,m2,np.sqrt(v2),-86,14,5,.05,4); k=PT>.5; bins(q1[k],V[k],E[k],-86,14,8,3.,5)
for a,b in zip(d1,dm):
    if -90<a<5: B.append((2,a,10**(b/5-2),.02*10**(b/5-2)))
B=np.array(B); F=Frame(8.122,.0208,(12.9,245.6,7.78)); mk=lambda v0,q,rc,Md: np.array([v0*KMS,q,rc,Md*1e10,3.,.28,5e9,1.])
def vc(pot,R=8.122):
    W=pot[0]**2*R*R/(R*R+pot[2]**2)+4.498502e-12*pot[3]*R*R/(R*R+(pot[4]+pot[5])**2)**1.5+4.498502e-12*pot[6]*R/(R+pot[7])**2; return np.sqrt(W)/KMS
def res(x,full=False):
    pot=mk(*x[5:9]); s=track(F,F.to_gal(-40.,*x[:5]),pot,32.,48.); o=[]
    for t,a,y,e in B: o.append((np.interp(a,s[0],s[int(t)])-y)/e)
    o=np.array(o); return o if full else np.r_[np.sign(o)*np.sqrt(2*(np.sqrt(1+o*o)-1)),(vc(pot)-233.4)/3.,(x[6]-.9)/.1,(x[8]-6.8)/1.5,(x[7]-8.)/4.]
f=least_squares(res,[0.,7.8,-13.4,-3.2,0.,190.,.9,8.,6.8],x_scale=[.1,.2,.1,.1,3,5,.05,2.,.5]); r=res(f.x,True); pot=mk(*f.x[5:9]); w0=F.to_gal(-40.,*f.x[:5])
print('fit phi2 %.3f d %.3f mu1 %.3f mu2 %.3f vr %.1f | v0 %.1f q %.3f rc %.1f Md %.2f'%tuple(f.x),'vc(R0) %.1f vc(18) %.1f'%(vc(pot),vc(pot,18.))); 
for t,n in((1,'phi2 deg'),(2,'dist kpc'),(3,'mu1'),(4,'mu2'),(5,'vr')): k=B[:,0]==t; print('%-9s points %d rms/err %.2f rms %.3f'%(n,k.sum(),np.sqrt((r[k]**2).mean()),np.sqrt(((r*B[:,3])[k]**2).mean())))
np.savez(H+'/data/orbit_modern.npz',w0=w0,pot=pot); a=np.empty((4000,6)); lib.orbit(P(w0),P(pot),-.5,2,4000,P(a)); R=np.sqrt((a[:,:3]**2).sum(1)); print('peri %.1f apo %.1f kpc zmax %.1f'%(R.min(),R.max(),np.abs(a[:,2]).max()),'RESULT orbit done')
if '-v' in sys.argv:
    s=track(F,w0,pot,32.,48.); f9,w9,p9=galaxy('log19'); s9=track(f9,w9,p9,32.,48.)
    for t,a,y,e in B: print('%d phi1 %6.1f data %8.3f +- %.3f  modern %8.3f  printed19 %8.3f'%(t,a,y,e,np.interp(a,s[0],s[int(t)]),np.interp(a,s9[0],s9[int(t)])))
