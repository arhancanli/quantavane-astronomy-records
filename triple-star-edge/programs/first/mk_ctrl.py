import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import *
rng=np.random.default_rng(11); o1=open(L+'data/nb/c1.in','w'); o2=open(L+'data/nb/c2.in','w'); o3=open(L+'data/nb/c3.in','w')
C=[('HD152246',15.38,3.309,18.05,6.003441,.0774,470.552,.7484,29.3),('lamTau_e05',6.59,1.80,.667,3.95295,0.,33.0248,.054,0.),('lamTau_e15',6.59,1.80,.667,3.95295,0.,33.0248,.15,0.)]
for d in rows(L+'data/L.csv'):
    if f(d['Pout'])<330 and 'NSS' not in d['ni']+d['no'] and f(d['m1'])>0 and f(d['m2'])>0 and f(d['m3'])>0 and f(d['x_MA01'])>-.1: C.append(('MSC_'+d['wds']+'_'+d['no'].replace(' ','')[:14].replace(':',''),f(d['m1']),f(d['m2']),f(d['m3']),f(d['Pin']),f(d['ein']),f(d['Pout']),f(d['eout']),0.))
print('known compact triples',len(C)); 
for c in C:
    n,a,b,m3,Pi,ei,Po,eo,inc=c; x=float(np.log10(Po/Pi/Rcrit('MA01',eo,ei,m3/(a+b),1,np.radians(inc)))); print(n,'P %.4f %.3f e %.3f %.3f x %.3f'%(Pi,Po,ei,eo,x)) if x<.35 or n[0]!='M' else None
    for d in range(3): print(f'{n}:{d}',a,b,m3,Pi,ei,rng.uniform(0,6.28),rng.uniform(0,6.28),Po,eo,rng.uniform(0,6.28),rng.uniform(0,6.28),inc,0,100000 if x<.35 else 10000,0,32,file=o1)
    for d in range(3): Pc=.5*Pi*float(Rcrit('MA01',eo,ei,m3/(a+b))); print(f'{n}_half:{d}',a,b,m3,Pi,ei,rng.uniform(0,6.28),rng.uniform(0,6.28),Pc,eo,rng.uniform(0,6.28),rng.uniform(0,6.28),0,0,10000,0,60,file=o2)
for k in range(600):
    qi,qo=10**rng.uniform(-2,0),10**rng.uniform(-2,2); ei,eo=rng.uniform(0,.95,2); inc=np.arccos(rng.uniform(-1,1)); m1=1/(1+qi); m2=qi/(1+qi); rr=rng.uniform(.3,2.); a=rr*2.8*((1+qo)*(1+eo)/np.sqrt(1-eo))**.4*(1-.3*inc/np.pi)/(1-eo); Po=10*(a**3/(1+qo))**.5
    st=[int(a>F[nm](eo,ei,qo,qi,inc)) for nm in('MA01','V22','EK95')]; print('T%d:%d%d%d:%.3f:%.2f:%.2f:%.0f'%(k,*st,rr,ei,eo,np.degrees(inc)),m1,m2,qo,10.,ei,rng.uniform(0,6.28),rng.uniform(0,6.28),Po,eo,rng.uniform(0,6.28),rng.uniform(0,6.28),np.degrees(inc),rng.uniform(0,360),100,0,int(40/(1-ei)**1.5),file=o3)
