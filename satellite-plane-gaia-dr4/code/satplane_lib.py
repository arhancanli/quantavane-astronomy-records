"""satplane library: Galactocentric vectors, orbital poles, plane and isotropic models (conditional on the sky position)."""
import numpy as np
K=4.740470446
R0,ZSUN=8.122,0.0208; VSUN=np.array([12.9,245.6,7.78])   # Drimmel & Poggio 2018 as in Martinez-Garcia 2026 (x towards the centre, y rotation, z north)
NPL=(169.3,-2.8)                                         # published plane normal (Pawlowski & Kroupa 2013; Fritz et al. 2018)
def unit(l,b):
    l,b=np.radians(l),np.radians(b); return np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
# ICRS -> Galactic matrix (Hipparcos definition)
AG=np.array([[-0.0548755604162154,-0.8734370902348850,-0.4838350155487132],[0.4941094278755837,-0.4448296299600112,0.7469822444972189],[-0.8676661490190047,-0.1980763734312015,0.4559837761750669]])
def basis(ra,dec):
    a,d=np.radians(ra),np.radians(dec)
    r=np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]); e=np.array([-np.sin(a),np.cos(a),0]); n=np.array([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)])
    return AG@r,AG@e,AG@n
def gal(ra,dec,D,pmra,pmdec,vlos):
    """arrays of N draws -> Galactocentric positions (N,3) kpc and velocities (N,3) km/s"""
    r,e,n=basis(ra,dec); D=np.atleast_1d(D)[:,None]; X=D*r+np.array([-R0,0,ZSUN])
    V=np.atleast_1d(vlos)[:,None]*r+K*D*(np.atleast_1d(pmra)[:,None]*e+np.atleast_1d(pmdec)[:,None]*n)+VSUN
    return X,V
def poles(X,V):
    L=np.cross(X,V); return L/np.linalg.norm(L,axis=1)[:,None]
def lb(p): p=np.atleast_2d(p); return np.degrees(np.arctan2(p[:,1],p[:,0]))%360,np.degrees(np.arcsin(np.clip(p[:,2],-1,1)))
def vtan(X,V):
    rh=X/np.linalg.norm(X,axis=1)[:,None]; vr=(V*rh).sum(1); return np.sqrt(np.maximum((V**2).sum(1)-vr**2,0)),vr
def i0e(x):
    from scipy.special import i0e as f; return f(x)
def lnpl(cosq,s,f,k,c):
    """density of the pole direction on its great circle relative to uniform. cosq=p.n, s=sin(angle between position and normal)"""
    A=2*k/(1-np.exp(-2*k))
    num=f*A*(c*np.exp(k*(cosq-1))+(1-c)*np.exp(k*(-cosq-1)))+(1-f)
    den=f*A*np.exp(k*(s-1))*i0e(k*s)+(1-f)
    return num/den
