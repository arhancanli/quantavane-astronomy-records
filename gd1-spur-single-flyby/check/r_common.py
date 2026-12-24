"""Referee's own geometry: GD-1 frame from the matrix of Koposov+2010, motions rotated by the derivative of the unit vector (not by the lane's formulae)."""
import numpy as np, os
C=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(C)
R=np.array([[-0.4776303088,-0.1738432154,0.8611897727],[0.510844589,-0.8524449229,0.111245042],[0.7147776536,0.4930681392,0.4959603976]])
def frame(ra,de,pr=None,pd=None):
    a,d=np.radians(ra),np.radians(de); u=np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]); w=R@u; p1=np.arctan2(w[1],w[0]); p2=np.arcsin(w[2])
    if pr is None: return np.degrees(p1),np.degrees(p2)
    du=np.array([-np.sin(a)*pr-np.sin(d)*np.cos(a)*pd, np.cos(a)*pr-np.sin(d)*np.sin(a)*pd, np.cos(d)*pd]); dw=R@du; rho=np.hypot(w[0],w[1])
    m1=(w[0]*dw[1]-w[1]*dw[0])/rho**2*np.cos(p2); m2=dw[2]/np.cos(p2); return np.degrees(p1),np.degrees(p2),m1,m2
def cov(ra,de,ea,ed,rho):
    _,_,a1,a2=frame(ra,de,np.ones_like(ra),0*ra); _,_,b1,b2=frame(ra,de,0*ra,np.ones_like(ra)); c=rho*ea*ed
    return a1**2*ea**2+b1**2*ed**2+2*a1*b1*c, a2**2*ea**2+b2**2*ed**2+2*a2*b2*c, a1*a2*ea**2+b1*b2*ed**2+(a1*b2+a2*b1)*c
