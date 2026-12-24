# referee check2: own three-star model of the extra dips, from the published numbers only (chain samples + Table 1 + inner ephemeris). Written from the geometry, not copied.
# Frame: z away from observer, x along the sky so that the pair's barycentre moves toward -x when it is behind star C. Units: Rsun, day, Msun.
import json,os,numpy as np
PUB=os.path.expanduser('~/quantavane-astronomy-records/triple-star/')
_I=json.load(open(PUB+'data/inner_421.json')); PI,TI,TH=_I['P'],_I['T0'],_I['th']
G=2942.2062 # Rsun^3 Msun^-1 d^-2
NAMES=['MA','K1','RA','RC','MC','P','T','h','k','cosi','cin','fC','gam','ljit','dOm']
def pars(q):
    d=dict(zip(NAMES,map(float,q))); d['e']=d['h']**2+d['k']**2; d['w']=np.arctan2(d['k'],d['h'])
    # companion mass from K1 (edge-on, circular) by bisection
    fm=d['K1']**3*86400.*PI/(2*np.pi*1.32712440018e11); lo,hi=.001,5.
    for _ in range(60):
        m=(lo+hi)/2; lo,hi=(m,hi) if m**3/(d['MA']+m)**2<fm else (lo,m)
    d['MB']=m; M2=d['MA']+m; M3=M2+d['MC']; d['ai']=(G*M2*(PI/2/np.pi)**2)**(1/3); d['ao']=(G*M3*(d['P']/2/np.pi)**2)**(1/3); d['aA']=d['ai']*m/M2; return d
def orient(d,t,tref=3600.):
    """cos(inclination) and node of the pair's orbit at time t: own numerical integration (RK4) of the quadrupole secular equations for the two spin axes"""
    ci=d['cosi']; no=np.array([0,-np.sqrt(1-ci*ci),ci]); c=d['cin']; s=np.sqrt(1-c*c); ni=np.array([s*np.sin(d['dOm']),-s*np.cos(d['dOm']),c])
    M2=d['MA']+d['MB']; M3=M2+d['MC']; Li=d['MA']*d['MB']/M2*np.sqrt(G*M2*d['ai']); Lo=M2*d['MC']/M3*np.sqrt(G*M3*d['ao']*(1-d['e']**2))
    # torque: dLi/dt = K (ni.no) ni x no ; K=3/4 G mu_i a_i^2 MC / (ao^3 (1-e^2)^1.5)
    K=.75*G*(d['MA']*d['MB']/M2)*d['ai']**2*d['MC']/(d['ao']**3*(1-d['e']**2)**1.5)
    def f(y): a,b=y[:3],y[3:]; x=np.cross(a,b)*(a@b)*K; return np.concatenate([x/Li,-x/Lo])
    y=np.concatenate([ni,no]); n=max(1,int(abs(t-tref)/50)); h=(t-tref)/n
    for _ in range(n): k1=f(y); k2=f(y+h/2*k1); k3=f(y+h/2*k2); k4=f(y+h*k3); y=y+h/6*(k1+2*k2+2*k3+k4)
    return y[2],np.arctan2(y[0],-y[1])
_T={}
def shade(p,u1,u2,N=241):
    """light of A lost against distance (in RA) for an opaque disk p: sum over a pixel grid of the limb darkened disk"""
    key=(round(p,3),u1,u2)
    if key in _T: return _T[key]
    g=(np.arange(N)+.5)/N*2-1; X,Y=np.meshgrid(g,g); r2=X*X+Y*Y; I=np.where(r2<1,1-u1*(1-np.sqrt(np.clip(1-r2,0,1)))-u2*(1-np.sqrt(np.clip(1-r2,0,1)))**2,0); D=np.linspace(0,1+p+.02,110); L=np.array([I[((X-x)**2+Y*Y)<p*p].sum() for x in D])/I.sum(); L[-1]=0; _T[key]=(D,L); return D,L
def kepler(d,t):
    """true longitude minus... position of the pair's barycentre relative to C: angle u from +x, u=90 deg = pair behind; and r/a"""
    e,w=d['e'],d['w']; E0=2*np.arctan2(np.sqrt(1-e)*np.sin((np.pi/2-w)/2),np.sqrt(1+e)*np.cos((np.pi/2-w)/2)); M=(E0-e*np.sin(E0)+2*np.pi*(t-d['T'])/d['P']); E=M.copy()
    for _ in range(40): E=M+e*np.sin(E)
    X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); c,s=np.cos(w),np.sin(w); return X*c-Y*s,X*s+Y*c # (cos,sin) components times r/a
def dips(d,t,turn=1,swing=1.,dT=0.,prec=True,u=(.24,.29),dP=0.,Tfix=None,tref=3600.,both=True,ret_x=False):
    """relative loss of light at times t (negative numbers). swing scales the pair's motion of A along the track; dT moves the outer clock; dP changes the period about Tfix"""
    t=np.asarray(t,float); D=dict(d); D['T']=d['T']+dT
    if dP: D['P']=d['P']+dP; D['T']=Tfix+(d['T']+dT-Tfix)*D['P']/d['P'] if Tfix else D['T']
    F=np.zeros(len(t)); ph=(t-D['T'])/D['P']; near=np.abs(ph*2-np.round(ph*2))/2*D['P']<2.6; sep=np.full(len(t),99.)
    pr,ls=shade(D['RC']/D['RA'],*u)
    for h in np.unique(np.round(ph[near]*2)):
        j=near&(np.round(ph*2)==h); tt=t[j]; c,O=orient(D,D['T']+h/2*D['P'],tref) if prec else (D['cin'],D['dOm']); X,Y=kepler(D,tt); f=2*np.pi*(tt-TI)/PI
        a=-D['aA']*np.sin(f)*turn*swing; b=D['aA']*np.cos(f)*c; x=D['ao']*X+a*np.cos(O)-b*np.sin(O); y=D['ao']*Y*D['cosi']+a*np.sin(O)+b*np.cos(O); s=np.hypot(x,y)/D['RA']; sep[j]=s
        if h%2==0: F[j]=-(1-D['fC'])*np.interp(s,pr,ls,right=0)
        elif both: # C behind A: share of the uniform small disk hidden, same table with no limb darkening and roles exchanged
            p=D['RC']/D['RA']; _,l0=shade(p,0.,0.); m=l0.max(); F[j]=-D['fC']*np.interp(s,_,l0/m,right=0)
    return (F,sep) if ret_x else F
def ordinary(t):
    d,w,i,a,b,c,e,d2=TH; p=(np.asarray(t)-TI+PI/2)%PI-PI/2; tr=lambda q,D:-D*np.clip((w-np.abs(q))/i,0,1); return tr(p,d)+a*np.cos(4*np.pi*p/PI)+b*np.cos(2*np.pi*p/PI)+c*np.sin(2*np.pi*p/PI)+e*np.sin(4*np.pi*p/PI)+tr(np.abs(p)-PI/2,d2)
def inph(t): return (np.asarray(t)-TI+PI/2)%PI-PI/2
EPO=np.array([1650,2350,3080,3850,4100.]); CIV=np.array([.033,.045,.046,.037,.051]); SIV=np.array([.012,.006,.007,.011,.008]) # printed in section 4
def chain(v='1',frac=.5):
    C=np.load(PUB+'data/chain_%s.npz'%v)['C']; return C[int(len(C)*frac):].reshape(-1,15)
def shapechi(d): return sum(((abs(orient(d,x)[0])-c)/s)**2 for x,c,s in zip(EPO,CIV,SIV))
