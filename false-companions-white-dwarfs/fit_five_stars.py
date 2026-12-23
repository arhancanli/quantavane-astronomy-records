"""Fits the raw Gaia DR4 positions of the five stars with the radial velocity as a free number, without a companion. Needs only numpy and positions_five_stars.csv. Reproduces the column velocity_from_positions of five_stars.csv.
Model: straight line in space, xi(t) = mu t / (1 + rho t), parallax(t) = plx / (1 + rho t), rho = v plx / AU; position along the scan = (a + xi_ra) sin(psi) + (d + xi_dec) cos(psi) + plx(t) f."""
import numpy as np,csv,os
AU=1.495978707e8; YR=365.25*86400; M=np.pi/648e6
RHO=lambda v,plx: v*plx*M/AU*YR
def fitlin(d,v,c=None,quad=False,free=False,it=30):
    """robust straight-line fit at velocity v; c = companion displacement along scan; quad: two accelerations free; free: velocity free. returns params, cov, robust chi2, scale"""
    t,p,f,w,e,_=d; s,k=np.sin(p),np.cos(p); y=w-(0 if c is None else c); x=fitlin(d,v,c,quad)[0][:5] if free else np.array([0,0,1.,0,0]); wt=np.ones(len(t)); out=None; vv=v
    for n in range(it):
        r=RHO(vv,x[2]); q=1/(1+r*t); C=[s,k,f*q,t*q*s,t*q*k]
        if quad: C+=[t*t/2*s,t*t/2*k]
        if free: g=-(x[3]*s+x[4]*k)*t*t*q*q*RHO(1.,x[2])-f*x[2]*t*q*q*RHO(1.,x[2]); C+=[g]
        Am=np.array(C).T; yy=y+(g*vv if free else 0); W=np.sqrt(wt)/e; N=(Am*W[:,None]); X=np.linalg.lstsq(N,yy*W,rcond=None)[0]; rr=(yy-Am@X)/e; sc=1.4826*np.median(abs(rr)); wt=1/(1+(rr/(3*max(sc,.5)))**2)**1
        x=X[:5]
        if free: vv=X[-1]
        out=X
    S=max(1.,sc); chi=float((9*S*S*np.log1p((rr/(3*S))**2)).sum()); cov=np.linalg.inv(N.T@N)*S*S*1.15; return out,cov,chi,S
if __name__=='__main__':
    D=os.path.dirname(os.path.abspath(__file__))+'/'; F={int(r['source_id']):r for r in csv.DictReader(open(D+'five_stars.csv'))}; P=[r for r in csv.DictReader(open(D+'positions_five_stars.csv'))]
    for s,r in F.items():
        d=np.array([[float(q['years_from_J2017.5']),np.radians(float(q['scan_angle_deg'])),float(q['parallax_factor']),float(q['position_along_scan_mas']),float(q['error_mas']),float(q['transit'])] for q in P if int(q['source_id'])==s]).T
        x,c,l,S=fitlin(d,0.,None,free=True); print('%-34s velocity %7.1f +- %4.1f km/s (table %7.1f), parallax %.3f mas, velocity used by DR4 %7.1f'%(r['name'],x[5],c[5,5]**.5,float(r['velocity_from_positions']),x[2],float(r['velocity_used'])))
