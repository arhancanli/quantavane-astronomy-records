"""Fit of a full three-body motion to the raw Gaia positions of one star (and, apart, to its velocities), for both possible nodes; then the velocities it predicts.
Coordinates: north, east, away from us. Star 1 is taken as the only light. args: folder of the second program, output folder, number of draws"""
import sys; O=sys.argv[2]; ND=int(sys.argv[3]); sys.argv=sys.argv[:2]; sys.path.insert(0,sys.argv[1])
from ck2_lib import *; from ck2_orb import transits,base,kep
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
import json
ID='5631957531114701056'; d=np.load(D+'ep/%s.npz'%ID); t,w,s,psi,pf=transits(d['e']); T=sample(); j=list(T['id']).index(ID); M1=float(T['M1'][j]); GM=4*np.pi**2/365.25**2; R=np.radians
v=d['rv']; v=v[(v[:,3]>0)&np.isfinite(v[:,1])]; tv=v[:,0]-2739.375; vv=v[:,1]; sv=np.hypot(v[:,2],1.8)
JIT=.003; s=np.hypot(s,JIT); KMS=1731.4568   # au per day in km/s
def elem(mu,P,e,inc,Om,om,M):
    a=(mu*(P/2/np.pi)**2)**(1/3); E=float(kep(np.array([M]),e)[0]); X=a*(np.cos(E)-e); Y=a*np.sqrt(1-e*e)*np.sin(E); n=2*np.pi/P/(1-e*np.cos(E)); VX=-a*np.sin(E)*n; VY=a*np.sqrt(1-e*e)*np.cos(E)*n
    c,k=np.cos,np.sin; p=np.array([c(Om)*c(om)-k(Om)*k(om)*c(inc),k(Om)*c(om)+c(Om)*k(om)*c(inc),k(om)*k(inc)]); q=np.array([-c(Om)*k(om)-k(Om)*c(om)*c(inc),-k(Om)*k(om)+c(Om)*c(om)*c(inc),c(om)*k(inc)]); return X*p+Y*q,VX*p+VY*q
def rhs(_,y,m2,m3):
    r,Q=y[:3],y[3:6]; M=M1+m2; a=Q+m2/M*r; b=Q-M1/M*r; f1=r/(r@r)**1.5; fa=a/(a@a)**1.5; fb=b/(b@b)**1.5
    return np.concatenate([y[6:],-GM*M*f1+GM*m3*(fb-fa),-GM*(M+m3)/M*(M1*fa+m2*fb)])
def star1(x,times):
    """position (au) and speed (au/d) of star 1 about the common centre. x: Pout eo cos_io Oo wo Mo m3 | Pin ei cos_ii Oi wi Mi m2 | parallax. angles are those of the LIGHT, so the partner is opposite"""
    Po,eo,co,Oo,wo,Mo,m3,Pi,ei,ci,Oi,wi,Mi,m2,_=x; M=M1+m2; r,rv=elem(GM*M,Pi,ei,np.arccos(ci),Oi,wi+np.pi,Mi); Q,Qv=elem(GM*(M+m3),Po,eo,np.arccos(co),Oo,wo+np.pi,Mo); y0=np.r_[r,Q,rv,Qv]; out=np.empty((len(times),12))
    for sg in(1,-1):
        k=np.where(times>=0 if sg>0 else times<0)[0]
        if len(k)==0: continue
        u=np.sort(times[k]*sg); sol=solve_ivp(rhs,(0,sg*u[-1]),y0,method='DOP853',t_eval=sg*u,rtol=1e-9,atol=1e-12,args=(m2,m3)); out[k[np.argsort(times[k]*sg)]]=sol.y.T
    return -(m2/M)*out[:,:3]-m3/(M+m3)*out[:,3:6],-(m2/M)*out[:,6:9]-m3/(M+m3)*out[:,9:]
B=np.delete(base(t,psi,pf),2,1)   # all but the parallax
def res(x,rv=0,full=0):
    p,_=star1(x,t); y=w-x[14]*(pf+p[:,0]*np.cos(psi)+p[:,1]*np.sin(psi)); q=np.linalg.lstsq(B/s[:,None],y/s,rcond=None)[0]; r=(y-B@q)/s
    if rv:
        V=star1(x,tv)[1][:,2]*KMS; W=1/sv; g=((vv-V)*W*W).sum()/(W*W).sum(); r=np.r_[r,(vv-V-g)*W]
        if full: return r,g
    return r
g=lambda c:float(T[c][j]); sc=np.array([.7,.004,.007,.014,.02,.02,.01,.16,.05,.05,.17,.25,.2,.005,.01])
def start(node):   # outer node turned as the velocities want; inner node as listed or turned
    k=0 if node=='listed' else np.pi; m2=float(T['M2'][j]); m3=float(T['M3'][j])
    return np.array([g('Po'),g('eo'),np.cos(R(g('io'))),R(g('Oo'))+np.pi,R(g('wo'))+np.pi,-2*np.pi*g('To')/g('Po'),m3,g('Pi'),g('ei'),np.cos(R(g('ii'))),R(g('Oi'))+k,R(g('wi'))+k,-2*np.pi*g('Ti')/g('Pi'),m2,g('plx')])
def tilt(x): return np.degrees(np.arccos(np.clip(x[2]*x[9]+np.sqrt((1-x[2]**2)*(1-x[9]**2))*np.cos(x[3]-x[10]),-1,1)))
def kepler(x,times,inner=1):   # the same start values without the mutual pull
    m2=x[13]; m3=x[6]; M=M1+m2; V=[]
    for q in times:
        r,rv=elem(GM*M,x[7],x[8],np.arccos(x[9]),x[10],x[11]+np.pi,x[12]+2*np.pi*q/x[7]); Q,Qv=elem(GM*(M+m3),x[0],x[1],np.arccos(x[2]),x[3],x[4]+np.pi,x[5]+2*np.pi*q/x[0]); V.append(-(m2/M)*rv*inner-m3/(M+m3)*Qv)
    return np.array(V)
if __name__=='__main__':
    print('transits',len(t),'visits',len(tv),'M1 %.3f'%M1,flush=True); out={}; J0=2457936.875; days=np.array([2461451.5+14*k for k in range(-1,6)]+[2461526.5]+[2461451.5+14*k for k in range(6,10)])-J0   # JD 2461451.5 = 15 Feb 2027 0h UT, 2461526.5 = 1 May
    lo=np.full(15,-np.inf); hi=np.full(15,np.inf); lo[[1,8]]=0; hi[[1,8]]=.9; lo[[2,9]]=-1; hi[[2,9]]=1; lo[[6,13]]=1e-3; hi[[6,13]]=3
    for node in('listed','turned'):
        best=None
        for dw in(0,1.2,-1.2):
            x=start(node); x[11]+=dw; x[12]-=dw; r=least_squares(res,x,bounds=(lo,hi),x_scale=sc,max_nfev=40)
            if best is None or r.cost<best.cost: best=r
        x=best.x; c=2*best.cost; rr,gam=res(x,1,1); C=np.linalg.inv(best.jac.T@best.jac)*max(1,c/(len(t)-19)); rng=np.random.default_rng(5); P=[]; Tt=[]; K=[]; Y=[]
        for k in range(ND):
            y=rng.multivariate_normal(x,C); y[[1,8]]=np.clip(abs(y[[1,8]]),0,.9); y[[2,9]]=np.clip(y[[2,9]],-1,1); y[13]=max(y[13],.002); Y.append(y); P.append(star1(y,days)[1][:,2]*KMS); Tt.append(tilt(y)); K.append(kepler(y,days)[:,2]*KMS)
        P=np.array(P); K=np.array(K); y0=star1(x,days)[1][:,2]*KMS; b=least_squares(lambda q:res(q,1),x,bounds=(lo,hi),x_scale=sc,max_nfev=25); gb=res(b.x,1,1)[1]; yb=star1(b.x,days)[1][:,2]*KMS
        out[node]=dict(chi2_positions=c,chi2_velocities_added=float((rr[len(t):]**2).sum()),chi2_joint=2*b.cost,tilt=tilt(x),tilt_joint=tilt(b.x),tilt_draws=list(np.percentile(Tt,[5,50,95])),gamma=gam,gamma_joint=gb,x=list(x),x_joint=list(b.x),err=list(np.sqrt(np.diag(C))),jd=list(days+J0),v=list(y0),v_joint=list(yb),v_draw_med=list(np.median(P,0)),v_draw_sd=list(1.4826*np.median(abs(P-np.median(P,0)),0)),v_kepler=list(np.median(K,0)),change_15feb_1may=list(np.percentile(P[:,7]-P[:,1],[16,50,84])),change_kepler=list(np.percentile(K[:,7]-K[:,1],[16,50,84])),change_joint=float(yb[7]-yb[1]))
        z=out[node]; print(node,'chi2 positions %.1f'%c,'with velocities %.1f'%(2*b.cost),'tilt %.1f'%z['tilt'],'joint %.1f'%z['tilt_joint'],'draws',np.round(z['tilt_draws'],1),'Pin %.2f ei %.3f i_in %.1f m2 %.3f m3 %.3f plx %.3f'%(x[7],x[8],np.degrees(np.arccos(x[9])),x[13],x[6],x[14]),'| 15 Feb to 1 May: three bodies',np.round(z['change_15feb_1may'],2),'joint %.2f'%z['change_joint'],'Kepler',np.round(z['change_kepler'],2),flush=True)
        print('   ',np.round(z['v_draw_med'],2),'+-',np.round(z['v_draw_sd'],2)); print('  K',np.round(z['v_kepler'],2),'gamma %.2f'%gam,flush=True); json.dump(out,open(O+'/nbody_fit.json','w'),indent=1); np.savez(O+'/nbody_draws_%s.npz'%node,x=x,C=C,draws=np.array(Y),v=P,days=days,xj=b.x)
    print('RESULT',flush=True)
