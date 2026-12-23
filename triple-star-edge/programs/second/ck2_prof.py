"""profile chi2 over the inner inclination (positions only) and joint fit with velocities for the two node choices"""
import sys; sys.path.insert(0,sys.argv[1]); from ck2_lib import *; from ck2_orb import *
i=sys.argv[2]; d=np.load(D+'ep/%s.npz'%i); t,w,s,psi,pf=transits(d['e']); z=Star(t,w,s,psi,pf); T=sample(); j=list(T['id']).index(i); z.setj(.003)
v=d['rv']; v=v[(v[:,3]>0)&np.isfinite(v[:,1])]; tv=v[:,0]-2739.375; R=np.radians
def TI(a,ci,O,w): return a*np.array([np.cos(w)*np.cos(O)-np.sin(w)*np.sin(O)*ci,np.cos(w)*np.sin(O)+np.sin(w)*np.cos(O)*ci,-np.sin(w)*np.cos(O)-np.cos(w)*np.sin(O)*ci,-np.sin(w)*np.sin(O)+np.cos(w)*np.cos(O)*ci])
B0=base(t,psi,pf)
def rvm(P,e,a,ci,w,m0,plx):
    E=kep(2*np.pi*tv/P-m0,e); nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return 29.7847*a/plx*np.sqrt(max(0,1-ci*ci))/(P/365.25)/np.sqrt(1-e*e)*(np.cos(nu+w)+e*np.cos(w))
sc=np.array([.7,.004,.01,.007,.014,.02,.02,.16,.05,.01,.1,.17,.25,.2])
x0=np.array([T['Po'][j],T['eo'][j],T['ao'][j],np.cos(R(T['io'][j])),R(T['Oo'][j]),R(T['wo'][j]),2*np.pi*T['To'][j]/T['Po'][j],T['Pi'][j],T['ei'][j],T['ai'][j],np.cos(R(T['ii'][j])),R(T['Oi'][j]),R(T['wi'][j]),2*np.pi*T['Ti'][j]/T['Pi'][j]])
def res(x,ci=None,rv=0,out=0):
    Po,eo,ao,co,Oo,wo,mo,Pi,ei,ai,c,Oi,wi,mi=x; c=c if ci is None else ci
    m=orb(t,psi,1/Po,eo,mo)@TI(ao,co,Oo,wo)+orb(t,psi,1/Pi,ei,mi)@TI(ai,c,Oi,wi); y=(w-m)/z.s; A=B0/z.s[:,None]; q=np.linalg.lstsq(A,y,rcond=None)[0]; r=y-A@q
    if rv:
        so=1 if rv in(1,2) else -1; si=1 if rv in(1,3) else -1; pl=q[2]; V=so*rvm(Po,eo,ao,co,wo,mo,pl)+si*rvm(Pi,ei,ai,c,wi,mi,pl); W=1/np.sqrt(v[:,2]**2+SJ**2); g=((v[:,1]-V)*W*W).sum()/(W*W).sum(); rr=(v[:,1]-V-g)*W; rr=np.sign(rr)*np.sqrt(np.where(abs(rr)<3,rr**2,6*abs(rr)-9)); r=np.r_[r,rr]
    return r
def fit(**k):
    best=None
    for do in(0,1.2,-1.2):
        for dm in(0,1.5,-1.5):
            y=x0.copy(); y[12]+=do; y[13]+=dm*(do==0); y[13]+=do
            lo=np.full(14,-np.inf); hi=np.full(14,np.inf); lo[[1,8]]=0; hi[[1,8]]=.95; lo[[3,10]]=-1; hi[[3,10]]=1; lo[[2,9]]=0; lo[0]=900; hi[0]=1300; lo[7]=140; hi[7]=158; lo[4]=x0[4]-1; hi[4]=x0[4]+1; lo[11]=x0[11]-1.4; hi[11]=x0[11]+1.4
            y=np.clip(y,lo+1e-6,hi-1e-6); r=least_squares(lambda x:res(x,**k),y,bounds=(lo,hi),x_scale=sc,max_nfev=80)
            if best is None or r.cost<best.cost: best=r
    return best
if __name__=='__main__':
    SJ=0; b=fit(); print('free chi2 %.1f, i_in %.1f'%(2*b.cost,np.degrees(np.arccos(b.x[10]))))
    for a in(33,): r=fit(ci=np.cos(R(a))); print('i_in %.1f chi2 %.1f'%(a,2*r.cost),'e_in %.2f a_in %.3f'%(r.x[8],r.x[9]),end=' | ')
    print()
    for SJ in(0,1.5,2.5):
        for rv,lab in((1,'both +'),(4,'both - (tilt by listed nodes, 114)'),(2,'out +, in -'),(3,'out -, in + (tilt 174)')):
            r=fit(rv=rv); x=r.x; o=x[4]; ii=x[11]; g=1 if rv in(1,4) else -1; J=np.degrees(np.arccos(x[3]*x[10]+g*np.sqrt((1-x[3]**2)*(1-x[10]**2))*np.cos(o-ii))); print('rv jitter %.1f'%SJ,lab,'chi2 %.1f'%(2*r.cost),'tilt %.0f'%J,end=' | ')
        print()
