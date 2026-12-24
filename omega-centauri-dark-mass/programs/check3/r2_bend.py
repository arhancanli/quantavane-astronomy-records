"""Second reader: bend of star A again, with the thinning of cluster stars towards the escape speed (King-like), own code."""
import numpy as np
from math import erf
G=4.30091e-3; AU=206264.8; pc=5430/AU
S=dict(A=(-.2596,-.0523,113.5,53.1),C=(-.4751,.7263,96.8,84.7))
def run(star,sl,M=(3.2e4,.12),cen=(-.15,.2,.40,.15),ve=66.,s=22.5,b=.5,p=0.,noise=True,n=600000):
    g=np.random.default_rng(3); x,y,vs,vl=S[star]; Ms=np.exp(g.normal(np.log(M[0]),M[1],n)); cx,cy=g.normal(cen[0],cen[1],n),g.normal(cen[2],cen[3],n); R=np.hypot(cx-x,cy-y)*pc
    z=10**g.uniform(-4,-.3,n); vlo=g.normal(vl,sl,n); r=np.hypot(R,z); E=(vs**2+vlo**2)/2-G*Ms/r; Et=ve**2/2
    f=np.where(E<0,b*(1+np.maximum(-E,0)/s**2)**p,np.where(E<Et,np.exp(-np.maximum(E,0)/s**2)-np.exp(-Et/s**2),0)); w=f*z
    a=G*Ms*R/r**3/3.0857e13*3.15576e7/4.74047/5.43*1e3; o=np.argsort(a); q=np.interp([.16,.5,.84],np.cumsum(w[o])/w.sum(),a[o]); th=np.degrees(np.arctan2(cx-x,cy-y)); ot=np.argsort(th); t=np.interp([.16,.5,.84],np.cumsum(w[ot])/w.sum(),th[ot]); oo=np.argsort(r); rm=np.interp(.5,np.cumsum(w[oo])/w.sum(),r[oo])*AU
    e=9.1 if star=='A' else 22.8; c=[float(w[a+g.normal(0,k,n)*noise>3*k].sum()/w.sum()) for k in (e,e/2.5)]; return 'bend %.1f (%.1f-%.1f) dir %.0f (%.0f..%.0f) r %.0f au 3s now %.2f 2028 %.2f'%(q[1],q[0],q[2],t[1],t[0],t[2],rm,*c)
for nm,k in (('as program 2',{}),('no noise in chance',dict(noise=False)),('bound stars fewer, .2',dict(b=.2)),('bound more, 1',dict(b=1.)),('f rises inward .25',dict(p=.25)),('f falls inward -.5',dict(p=-.5)),('M 20k',dict(M=(2e4,.01))),('M 45k',dict(M=(4.5e4,.01))),('centre program 1',dict(cen=(-.38,.2,.35,.15))),('centre Haeberle +-.3',dict(cen=(0.,.3,.77,.3))),('centre HB26 .35,.0 +-.3',dict(cen=(0.,.35,.34,.35))),('centre AvdM exact',dict(cen=(0,.02,0,.02))),('centre Goold min',dict(cen=(-.37,.1,.41,.1)))): print('A',nm.ljust(24),run('A',35.3,**k))
print('A printed error 23.5 ',run('A',23.5)); print('C',run('C',8.2))
