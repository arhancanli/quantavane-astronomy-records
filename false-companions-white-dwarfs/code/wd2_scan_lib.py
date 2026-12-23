"""geometry shared by the scan and the figure: path of a published orbit on the sky"""
import numpy as np
K=2*365.25*86400/1.495978707e8*np.pi/648e6     # mas/yr2 per (mas, mas/yr, km/s)
tt=np.linspace(-2.9,2.55,400); Bp=np.array([np.ones(400),tt]).T; Qb,_=np.linalg.qr(Bp); hh=tt*tt/2; hr=hh-Qb@(Qb.T@hh)
def kp(t,P,e,tp):
    m=2*np.pi*(t-tp)/P; E=m+e*np.sin(m); E=np.where(e>.8,np.pi*np.sign(np.sin(m))+0*m,E) if e>.8 else E
    m=np.mod(m+np.pi,2*np.pi)-np.pi; lo,hi=m-e-1e-9,m+e+1e-9
    for _ in range(50): c=(lo+hi)/2; g=c-e*np.sin(c)-m; lo=np.where(g<0,c,lo); hi=np.where(g<0,hi,c)
    E=(lo+hi)/2; return np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)
def path(r,n=''):
    P,e,tp=r['period'+n]/365.25,r['eccentricity'+n],r['t_periastron'+n]/365.25
    if not np.isfinite(P+e+tp): return None
    X,Y=kp(tt,P,min(e,.98),tp); a,w,i,O=r['semi_major_axis'+n],np.radians(r['arg_periastron'+n]),np.radians(r['inclination'+n]),np.radians(r['pos_ascending_node'+n])
    if np.isfinite(a+w+i+O): c,s,C,S,ci=np.cos(w),np.sin(w),np.cos(O),np.sin(O),np.cos(i); A,B,F,G=a*(c*C-s*S*ci),a*(c*S+s*C*ci),a*(-s*C-c*S*ci),a*(-s*S+c*C*ci)
    else: A,B,F,G=[r[k+'_thiele_innes'+n] for k in 'abfg']
    return (B*X+G*Y,A*X+F*Y) if np.isfinite(A+B+F+G) else None
