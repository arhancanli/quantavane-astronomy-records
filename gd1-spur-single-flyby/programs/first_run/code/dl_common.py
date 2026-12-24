import numpy as np,os,json
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RG=np.array([[-0.4776303088,-0.1738432154,0.8611897727],[0.510844589,-0.8524449229,0.111245042],[0.7147776536,0.4930681392,0.4959603976]])
def sky(ra,dec):
    a,d=np.radians(ra),np.radians(dec); v=RG@np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]); return np.degrees(np.arctan2(v[1],v[0])),np.degrees(np.arcsin(v[2]))
def pm(ra,dec,ma,md,ea=None,ed=None,rho=None):
    a,d=np.radians(ra),np.radians(dec); E=np.array([-np.sin(a),np.cos(a),0*a]); N=np.array([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)])
    p1,p2=map(np.radians,sky(ra,dec)); e1=np.array([-np.sin(p1),np.cos(p1),0*p1]); e2=np.array([-np.sin(p2)*np.cos(p1),-np.sin(p2)*np.sin(p1),np.cos(p2)]); E,N=RG@E,RG@N
    c=(E*e1).sum(0); s=(N*e1).sum(0); c2=(E*e2).sum(0); s2=(N*e2).sum(0); m1=c*ma+s*md; m2=c2*ma+s2*md
    if ea is None: return m1,m2
    A,B,C=ea**2,ed**2,rho*ea*ed; return m1,m2,c*c*A+s*s*B+2*c*s*C,c2*c2*A+s2*s2*B+2*c2*s2*C,c*c2*A+s*s2*B+(c*s2+s*c2)*C
SX=np.array([-37,-35.,-33.,-31.,-29.,-27.]); SY=np.array([.4,.5,.75,1.05,1.25,1.4])  # middle of the spur above the stream track, set from DR3 positions
BOX=(-36.,-27.,.35)
def template(name):
    """printed Fig. 4 of 1811.03631 read from the vector drawing: spur branch, phi1 -> (dmu1,dmu2)"""
    P=json.load(open(H+'/data/bonaca2019_fig4_points.json')); cx={'A':67,'B':219,'C':371}[name]; x0={'A':66.7,'B':218.62796,'C':370.55592}[name]
    a=np.array(P[f'{cx}_194']); b=np.array(P[f'{cx}_50']); x=(a[:,0]-x0-24.22368)/4.844736-50; m1=(a[:,1]-263.017079)/98.8074; m2=(b[:,1]-106.128628)/341.998890
    k=(x>-39)&(m1>.0)&(m2>.0); x,m1,m2=x[k],m1[k],m2[k]; top=np.argmax(x); lo=np.where((m1>.05))[0]; x,m1,m2=x[lo],m1[lo],m2[lo]
    o=np.argsort(m1); x,m1,m2=x[o],m1[o],m2[o]; t=np.argmax(x); x,m1,m2=x[:t+1],m1[:t+1],m2[:t+1]; o=np.argsort(x); x,m1,m2=x[o],m1[o],m2[o]
    return lambda p:(np.interp(p,x,m1),np.interp(p,x,m2)),(x[0],x[-1])
if __name__=='__main__':
    for n in 'ABC':
        f,r=template(n); print(n,'range',np.round(r,1),'dmu1 at -35,-34,-33,-32,-31,-30:',f(np.arange(-35,-29,1.))[0].round(3),'dmu2',f(np.arange(-35,-29,1.))[1].round(3))
