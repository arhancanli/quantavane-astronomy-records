import numpy as np, csv
L=__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','')
def f(x):
    try: return float(x)
    except: return np.nan
def rows(fn): return list(csv.DictReader(open(fn)))
# all return the critical a_out/a_in; q=m3/(m1+m2), qi=m2/m1<=1, inc in rad
def MA01(eo,ei,q,qi=1,inc=0.): return 2.8*((1+q)*(1+eo)/np.sqrt(1-eo))**.4*(1-.3*inc/np.pi)/(1-eo)
def EK95(eo,ei,q,qi=1,inc=0.):
    k=q**(-1/3.); g=np.maximum(qi,1e-3)**(-1/3.); return (1+3.7/k-2.2/(1+k)+1.4/g*(k-1)/(k+1))*(1+ei)/(1-eo)
def V22(eo,ei,q,qi=1,inc=0.):
    em2=np.maximum(0,1-5/3.*np.cos(inc)**2); et=np.maximum(ei,.5*em2)
    return 2.4*((1+q)/((1+et)*np.sqrt(1-eo)))**.4*((1-.2*et+eo)/8*(np.cos(inc)-1)+1)*(1+et)/(1-eo)
def T22(eo,ei,q,qi=1,inc=0.):
    p=1/np.asarray(q,float); i=np.asarray(inc,float); f_=10**(-.6+.04*p)*p**(.32+.1*p)
    g=np.where(i<np.pi/3,-.4*np.cos(i)+1.4,-.1773*i**4+1.1211*i**3-1.9149*i**2+.5022*i+1.6222); h=10**(-i*p**1.3/1500)
    r=1/(f_*g*h)/(1-eo); return np.where(p<=1.0001,r,np.nan)
F=dict(MA01=MA01,EK95=EK95,V22=V22,T22=T22)
def Rcrit(name,eo,ei,q,qi=1,inc=0.): return (F[name](eo,ei,q,qi,inc)**3/(1+q))**.5     # (a ratio)^3 = R^2 (1+q)
G_=1.0361e-7  # P K^3/(2 pi G) in Msun, d, km/s
def m2solve(P,K,e,m1,si=1.):
    fm=G_*P*np.abs(K)**3*(1-e*e)**1.5; m=np.full(np.broadcast(P,K,e,m1).shape,.3)
    for _ in range(60): m=(fm*(m1+m)**2)**(1/3.)/si
    return m
if __name__=='__main__':
    for eo in (0,.2,.4,.6,.8): print(eo,[(k,round(float(Rcrit(k,eo,0.,.5,1.)),2)) for k in F],'q=1.2',[(k,round(float(Rcrit(k,eo,0.,1.2,1.)),2)) for k in F],'retro',[(k,round(float(Rcrit(k,eo,0.,.5,1.,np.pi)),2)) for k in F])
