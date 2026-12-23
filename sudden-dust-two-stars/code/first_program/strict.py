"""rule v1 (series part). strict(D,S) -> list of dict for every star that passes; D tables, S = core.screen(D)"""
import numpy as np, sys; D0='collisions/'; sys.path.insert(0,D0+'code/first_program'); import core
def tcol(r):
    """colour temperature of the extra light from the 4.6/3.4 micron flux ratio"""
    T=np.arange(250,6000,10.); x=lambda l:14387.77/(l*T); y=(3.3526/4.6028)**3*(np.exp(x(3.3526))-1)/(np.exp(x(4.6028))-1)
    return float(np.interp(-r,-y,T)) if np.isfinite(r) and r>0 else np.nan
def strict(D,S,kcol=True):
    out=[]
    for s in S:
        i,sig,cl,on,d1,d2,s1,s2,r,b1,b2,r1,r2,late=s
        f1=core.F1*10**(-.4*b1)*(10**(.4*d1)-1); f2=core.F2*10**(-.4*b2)*(10**(.4*d2)-1); g1=.921*core.F1*10**(-.4*(b1-d1))*abs(d1/s1 if s1 else .03); g2=.921*core.F2*10**(-.4*(b2-d2))*d2/s2
        er=abs(r)*np.hypot(g1/f1,g2/f2) if f1 else 9; lo=(f2-2*g2)/max(f1+2*g1,1e-6); hot=f1>3*g1 and r>=.66 and r-.60>2*er and r<=6; cool=not hot and lo>1.5
        q=dict(i=int(i),cntr=int(D['cntr'][i]),cl=cl,on=on,sig=sig,d1=d1,d2=d2,s1=s1,s2=s2,r=r,er=er,T=tcol(r) if hot else tcol(lo),kind='hot' if hot else 'cool' if cool else '-',b1=b1,b2=b2,r2=r2,late=late,U=float(D['U'][i]) if 'U' in D else 0,J=float(D['j'][i]),K=float(D['k'][i]))
        w=[]
        if d2<.10: w.append('small')
        if cl==1 and on<3: w.append('short')
        if cl==1 and r2>.4*d2: w.append('noisy')
        if q['kind']=='-': w.append('colour')
        if abs(b1-b2)>.15: w.append('dusty')
        if kcol and not (-.15<q['K']-b2<.40): w.append('K-W2')
        if kcol and not (-.1<q['J']-q['K']<1.0): w.append('J-K')
        q['why']=','.join(w); out.append(q)
    return out
def fromseries(s,a1,a2,j=np.nan,k=np.nan,c=0,u=0):
    """one star from judge.series -> D"""
    n=len(s); f=lambda x:np.array(x,'f4')[None]
    return dict(cntr=np.array([c]),a1=np.array([a1]),a2=np.array([a2]),j=np.array([j]),k=np.array([k]),M1=f(s[:,1]),E1=f(s[:,2]),M2=f(s[:,3]),E2=f(s[:,4]),T=s[:,0],U=np.array([u]))
def show(q): return '%d on%d %s%d sig%.0f dW1 %.2f dW2 %.2f r %.2f+-%.2f T~%.0f W2base %.2f late %.2f U%.1f J-K %.2f [%s]'%(q['cntr'],q['on'],q['kind'],q['cl'],q['sig'],q['d1'],q['d2'],q['r'],q['er'],q['T'],q['b2'],q['late'],q['U'],q['J']-q['K'],q['why'])
