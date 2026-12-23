# Second program, estimator: normal scores in (u, error) cells for the speed, second harmonic for the direction.
import numpy as np,sys
from scipy.stats import norm
from pairs import *
UB=np.array([.12,.17,.22,.28,.35,.42,.5,.62,.8,1.,1.3,1.8,2.6,4.,13.]);NB=np.array([0,.04,.08,.13,.2,.28,.41])
T_=np.load(O+'template.npz');UC=np.sqrt(T_['E'][1:]*T_['E'][:-1])
def tmpl(pop,kind):
    y=T_[pop][:,kind];x=np.log(UC);w=np.ones(len(x));m=x>np.log(.3)
    c=np.polyfit(np.r_[x[m],np.log(.25)],np.r_[y[m],y[0]*0],2);return lambda u:np.polyval(c,np.log(np.clip(u,.25,12)))*(u>.25)
def iso(d,rng):
    # make the error ellipse round by adding noise along its short axis
    C=d['C'];a,b,c=C;tr,df=(a+b)/2,np.hypot((a-b)/2,c);an=.5*np.arctan2(2*c,a-b)+np.pi/2;n=rng.normal(size=len(a))*np.sqrt(2*df)
    q=dict(d);q['w']=d['w']+n*np.array([np.cos(an),np.sin(an)]);q['et']=np.sqrt(tr+df)/d['vN'];return q
def prep(d,umin,umax,etmax=.4,vmax=2.,vmin=.05,extra=None,nss=True):
    v=np.hypot(*d['w'])/d['vN'];m=d['ok']&(d['u']>umin)&(d['u']<umax)&(d['et']<etmax)&(v<vmax)&(v>vmin)&~(nss&d['nss'])
    if extra is not None: m&=extra
    q=subset(d,m);q['v']=v[m];q['x']=np.log(q['v']);q['psi']=np.arctan2(q['w'][1],q['w'][0])
    cell=np.digitize(q['u'],UB)*10+np.digitize(q['et'],NB);z=np.zeros(m.sum());r=np.zeros(m.sum());c=np.zeros(m.sum());y2=np.cos(2*q['psi'])
    for h in np.unique(cell):
        k=np.where(cell==h)[0];n=len(k)
        if n<25: continue
        o=np.argsort(q['x'][k]);zz=norm.ppf((np.arange(n)+.5)/n);z[k[o]]=zz;xs=q['x'][k[o]];e=max(.05,1.5*xs.std()*n**-.33)
        F=lambda t:np.clip(np.interp(t,xs,(np.arange(n)+.5)/n),.5/n,1-.5/n);g=(norm.ppf(F(xs+e))-norm.ppf(F(xs-e)))/2/e;r[k]=np.mean(g[(np.arange(n)>.01*n)&(np.arange(n)<.99*n)]);c[k]=y2[k].mean()
    q['z'],q['r'],q['c']=z,r,c;return q
def speed(q,axes,amp):
    # simultaneous fit of axis patterns with amplitude amp(u): returns coefficient vector and covariance (rotation null, analytic)
    if len(q['z'])<50: return np.full(len(axes),np.nan),np.full((len(axes),)*2,np.nan)
    X=[];Y=[]
    for a in axes: sb,al=angle(q,a);A=.5*sb*amp(q['u'])*q['r'];X.append(A*np.cos(2*al));Y.append(A*np.sin(2*al))
    X,Y=np.array(X),np.array(Y);F=(X@X.T+Y@Y.T)/2;I=np.linalg.inv(F);b=I@(X@q['z']);J=((X*q['z'])@(X*q['z']).T+(Y*q['z'])@(Y*q['z']).T)/2;return b,I@J@I
def direc(q,axes,amp):
    # y = cos2chi - c cos2phi, chi=psi-al. Under a common rotation by omega y -> cos(2w)(..)+sin(2w)(..)
    X=[];Y=[];P=np.exp(2j*q['psi'])-q['c']
    S=[]
    for a in axes: sb,al=angle(q,a);S.append(sb*amp(q['u'])*np.exp(-2j*al))
    S=np.array(S);var=np.mean(np.abs(P)**2)/2;W=S*P;F=(S@S.conj().T).real/2;I=np.linalg.inv(F);b=I@(W.real.sum(1)/2)*1.;b=I@(W.real.sum(1))/1./2
    J=(W@W.conj().T).real/2/4;return b,I@J@I
one=lambda u:1.+0*u
Xax=None
def line(name,b,C,scale=1.): return name+' '+' '.join(f'{x*scale:+.3f}+-{np.sqrt(v)*scale:.3f}({x/np.sqrt(v):+.1f}s)' for x,v in zip(b,np.diag(C)))
