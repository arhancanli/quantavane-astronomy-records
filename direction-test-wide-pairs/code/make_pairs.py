"""From Gaia DR4 rows to the columns of pairs.csv.gz (measured motion, error ellipse, mass, u, cuts).
L: dict with a, b = arrays (one row for each pair, for star 1 and star 2) with the columns ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error,
pmra_pmdec_corr, phot_g_mean_mag, bp_rp, ruwe, radial_velocity, radial_velocity_error, ipd_frac_multi_peak, tentative_parallax_bias (gaiadr4.gaia_source);
nss = True if one of the stars is in gaiadr4.nss_multiplicity (another star within 4 arcseconds; not a table of binary stars, see binary_stars.py for those); R = R_chance_align and ids = source_id of both stars from the catalogue of El-Badry et al. (2021).
Pairs taken from the catalogue: binary_type MSMS, parallax1 > 1.4, both G < 18, 200 < sep_AU < 60000, R_chance_align < 0.1, expected error of the velocity < 0.26 v_N."""
import numpy as np
from direction import axes,RG,GMs,A0,AU
MG=np.array([-1,1,2,3,3.6,4.2,4.7,5.2,5.75,6.35,7.0,7.6,8.2,8.8,9.4,10.4,11.6,13.1,15.]);MM=np.array([3.,2.2,1.85,1.45,1.27,1.12,1.02,.94,.86,.77,.70,.63,.57,.50,.44,.37,.23,.162,.10])      # absolute G -> solar masses
def unit(ra,de): return np.stack([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)],-1)
r=np.pi/180
def fr(ra,de): return np.stack([-np.sin(ra),np.cos(ra),0*ra],-1),np.stack([-np.sin(de)*np.cos(ra),-np.sin(de)*np.sin(ra),np.cos(de)],-1)
def raw(L):
    a,b=L['a'],L['b'];p1,p2=a[:,2]-np.nan_to_num(a[:,15]),b[:,2]-np.nan_to_num(b[:,15]);w1,w2=a[:,3]**-2,b[:,3]**-2;plx=(p1*w1+p2*w2)/(w1+w2);D=1000/plx
    k1,k2=unit(a[:,0]*r,a[:,1]*r),unit(b[:,0]*r,b[:,1]*r);k=k1+k2;k/=np.linalg.norm(k,axis=1)[:,None];d=k2-k1;s=np.linalg.norm(d,axis=1)*D*206264.806
    def vel(t): ea,ed=fr(t[:,0]*r,t[:,1]*r);return 4.74047/plx[:,None]*(t[:,4][:,None]*ea+t[:,6][:,None]*ed)
    rv=np.stack([a[:,12],b[:,12]]);er=np.stack([a[:,13],b[:,13]]);er=np.where(np.isfinite(rv),np.maximum(np.nan_to_num(er,nan=99),.3),1e6);rv=np.nan_to_num(rv)
    vr=(rv/er**2).sum(0)/(er**-2.).sum(0);evr=(er**-2.).sum(0)**-.5;kg=k@RG.T;no=evr>35;vr=np.where(no,-(kg@np.array([11.1,20.2,7.3])),vr);evr=np.where(no,35,evr)
    dv=(vel(b)+vr[:,None]*k2)-(vel(a)+vr[:,None]*k1);dv-=(dv*k).sum(1)[:,None]*k
    f2=(4.74047/plx)**2;c11=f2*(a[:,5]**2+b[:,5]**2);c22=f2*(a[:,7]**2+b[:,7]**2);c12=f2*(a[:,8]*a[:,5]*a[:,7]+b[:,8]*b[:,5]*b[:,7])
    n=d-(d*k).sum(1)[:,None]*k;n/=np.linalg.norm(n,axis=1)[:,None];t=np.cross(k,n);ea,ed=fr(np.arctan2(k[:,1],k[:,0]),np.arcsin(k[:,2]));cs,sn=(n*ea).sum(1),(n*ed).sum(1)       # n = cs east + sn north
    M=np.interp(a[:,9]+5*np.log10(plx/100),MG,MM)+np.interp(b[:,9]+5*np.log10(plx/100),MG,MM);u=s*AU/np.sqrt(GMs*M/A0)
    ok=(a[:,11]<1.4)&(b[:,11]<1.4)&~L['nss']&(a[:,14]<=2)&(b[:,14]<=2)&(abs(p1-p2)<4*np.sqrt(a[:,3]**2+b[:,3]**2+.02**2))&(s>200)&(L['R']<.1)
    ng=n@RG.T;l=np.degrees(np.arctan2(kg[:,1],kg[:,0]))%360;bb=np.degrees(np.arcsin(kg[:,2]));_,el,eb=axes(l,bb)
    return dict(ids=L['ids'],l=l,b=bb,D=D,s=s,M=M,u=u,pa=np.degrees(np.arctan2((ng*el).sum(1),(ng*eb).sum(1)))%360,v1=(dv*n).sum(1),v2=(dv*t).sum(1),c1=c11*cs**2+c22*sn**2+2*c12*cs*sn,c2=c11*sn**2+c22*cs**2-2*c12*cs*sn,c3=(c22-c11)*cs*sn+c12*(cs**2-sn**2),rv=evr*s/D/206264.806,R=L['R'],ok=ok)
