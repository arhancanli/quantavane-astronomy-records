# second program: pairs from ../../data/pairs.csv.gz (measured motion and error ellipse, no noise added)
import numpy as np,gzip,os
O=os.path.join(os.path.dirname(os.path.abspath(__file__)),'')
def load(sample,binaries=False):
    c=dict(wide='0',control='1',close='2')[sample];f=lambda x:float(x) if x.strip() else np.nan
    with gzip.open(O+'../../data/pairs.csv.gz','rt') as h: next(h);a=np.array([[f(x) for x in r.split(',')[3:17]] for r in h if r[0]==c and (binaries or r.rstrip().endswith(',0'))])
    l,b,D,s,M,u,pa,v1,v2,c1,c2,c3,rv,R=a.T;l,b,pa=np.radians(l),np.radians(b),np.radians(pa);k=np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)]);z=0*l
    sd=np.sin(pa)*np.array([-np.sin(l),np.cos(l),z])+np.cos(pa)*np.array([-np.sin(b)*np.cos(l),-np.sin(b)*np.sin(l),np.cos(b)]);vN=29.7847*np.sqrt(M/s)
    zz=D*k[2]+20.;Kz=-4.4e-11*np.tanh(zz/250.)*1.1;p=D*k;g=np.array([8200-p[0],-p[1],z]);g/=np.sqrt((g**2).sum(0));g=g*2.15e-10;g[2]=Kz;g/=np.sqrt((g**2).sum(0));C=np.array([c1+rv**2,c2,c3])
    return dict(u=u,s=s,D=D,M=M,vN=vN,w=np.array([v1,v2]),C=C,et=np.sqrt((C[0]+C[1])/2)/vN,k=k,sd=sd,td=np.cross(k.T,sd.T).T,g=g,R=R,ok=np.ones(len(l),bool),nss=np.zeros(len(l),bool))
def angle(d,a): a=np.broadcast_to(np.asarray(a,float).reshape(3,-1),d['k'].shape);c,q=(a*d['sd']).sum(0),(a*d['td']).sum(0);return c*c+q*q,np.arctan2(q,c)
def subset(d,m): return {k:(v[...,m] if isinstance(v,np.ndarray) else v) for k,v in d.items()}
