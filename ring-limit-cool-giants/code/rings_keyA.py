"""Key A (RULE.md): share of ringed planets from apparent size against mass. Functions used by the joint fit too."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,pandas as pd,ringfit as F,ringlib as R
RJ=.10276
def sample(verbose=False):
    e=pd.read_csv('data/catalogue_rows.csv',low_memory=False); e=e[(e.planet_status=='Confirmed')&e.detection_type.astype(str).str.contains('Transit')&(e.orbital_period>15)&e.mass.between(.3,13)&e.radius.notna()].copy(); n0=len(e)
    me=np.fmax(e.mass_error_min.abs(),e.mass_error_max.abs())/e.mass; re=(e.radius_error_min.abs()+e.radius_error_max.abs())/2/e.radius
    a=e.semi_major_axis.fillna((e.star_mass*(e.orbital_period/365.25)**2)**(1/3)); e['F']=(e.star_radius**2*(e.star_teff/5772)**4/a**2)/np.sqrt(1-e.eccentricity.fillna(0).clip(0,.95)**2)
    cb=e.name.str.lower().str.contains('kepler-16|kepler-34|kepler-35|kepler-47|kepler-453|kepler-1647|toi-1338|bebop|kepler-38|kepler-64|kepler-413|kepler-1661|tic 172900988')
    c={'mass error':me<.5,'radius error':re<.12,'irradiation':e.F<147,'age':~(e.star_age<.2),'grazing':~(e.impact_parameter+RJ*e.radius/e.star_radius>1),'one star':~cb}
    k=np.ones(len(e),bool)
    for n,v in c.items(): 
        if verbose: print('  cut',n,'removes',(k&~v).sum(),e.name[k&~v].tolist()[:14])
        k&=v.values
    e=e[k].copy(); e['sr_']=np.maximum(re[k],.02); e['sm_']=me[k]; 
    if verbose: print('transiting, P>15 d, 0.3-13 MJ:',n0,'-> used',len(e))
    return e
def loga(zones,QS=F.QS): return .5*np.log([R.area(F.geo(zones,q,0.)[0]) for q in QS])
def design(e,irr=True):
    x=np.log(e.mass.values); f=np.log(e.F.fillna(e.F.median()).values/10); return np.c_[np.ones(len(x)),x-.7,(x-.7)**2,f if irr else 0*f]
def logpdf(z,s,t4): return (-.5*z*z-np.log(s)-.9189385) if not t4 else (np.log(.375)-2.5*np.log(1+(z/.7071)**2/4)-np.log(s*.7071))   # Student 4, scaled to unit variance
def mcmc(y,X,se,sh,wq,LB=None,extra=None,t4=False,n=24000,seed=0,fix=None):
    """y ln R, X design, sh size shift per q, wq weight per q; LB: list per planet of array(nq) = mean over position angle of L/L0 times weight/wq, or None. extra: list of Bayes numbers of planets with key B only. returns samples of f, c, s"""
    rng=np.random.default_rng(seed); N=len(y); c0=np.linalg.lstsq(X,y,rcond=None)[0]; rs=y-X@c0; s0=max(np.std(rs),.03); LQ=np.ones((N,len(wq))) if LB is None else LB; ex=np.array([]) if extra is None else np.asarray(extra)
    lw=np.log(wq+1e-300)
    def lp(p):
        f,ls,c=p[0],p[1],p[2:]
        if not(0<=f<=1 and np.log(.01)<ls<np.log(.4)): return -1e99
        s=np.sqrt(np.exp(2*ls)+se**2); r=y-X@c; l0=logpdf(r/s,s,t4); z=(r[:,None]-np.atleast_2d(sh))/s[:,None]; l1=logpdf(z,s[:,None],t4)-l0[:,None]; B=np.sum(np.exp(lw+np.clip(l1,-700,50))*LQ,1)
        return l0.sum()+np.log(1-f+f*B).sum()+(np.log(1-f+f*ex).sum() if len(ex) else 0)
    D=X.shape[1]; H=np.linalg.pinv(X.T@X)*s0**2; Lc=np.linalg.cholesky(H+1e-12*np.eye(D)); p=np.r_[.05,np.log(s0),c0]; l=lp(p); o=np.empty((n,2+D)); sf,ss,sc=.08,.12,.9; acc=np.zeros(3); tr=np.zeros(3)
    for i in range(n):
        for w in range(3):
            q=p.copy()
            if w==0: q[0]=q[0]+sf*rng.normal() if rng.random()<.8 else rng.random(); q[0]=abs(q[0])
            elif w==1: q[1]+=ss*rng.normal()
            else: q[2:]+=sc*Lc@rng.normal(size=D)
            m=lp(q); tr[w]+=1
            if np.log(rng.random())<m-l: p,l=q,m; acc[w]+=1
        o[i]=p
        if i<3000 and i%100==99:
            r=acc/tr; sf*=np.exp(r[0]-.35); ss*=np.exp(r[1]-.4); sc*=np.exp(r[2]-.3); acc[:]=0; tr[:]=0
    return o[3000:]
def show(o,t): f=o[:,0]; print('%-44s f median %.3f  68%% %.3f-%.3f  95%% upper %.3f | width %.3f'%(t,np.median(f),*np.percentile(f,[16,84]),np.percentile(f,95),np.exp(np.median(o[:,1])))); return np.percentile(f,95)
def bvals(e,o,sh,wq,t4=False,irr=True):
    """Bayes number of each planet for a ring, at the median of the other numbers"""
    c=np.median(o[:,2:],0); s=np.hypot(np.exp(np.median(o[:,1])),e.sr_.values); r=np.log(e.radius.values)-design(e,irr)@c; l0=logpdf(r/s,s,t4); B=(np.exp(np.log(wq)+logpdf((r[:,None]-sh)/s[:,None],s[:,None],t4)-l0[:,None])).sum(1); return B,r/s
if __name__=='__main__':
    e=sample(True); y=np.log(e.radius.values); se=e.sr_.values; sh=loga(R.SATURN); wq=F.WG.sum(1); print('size factor by axis ratio',np.round(np.exp(sh),2),'weights',np.round(wq,3))
    X=design(e); o=mcmc(y,X,se,sh,wq); show(o,'A main (Saturn copy)'); B,z=bvals(e,o,sh,wq); i=np.argsort(-B)[:8]; print('largest Bayes numbers:',[(e.name.values[k],round(B[k],2),round(z[k],1)) for k in i])
    show(mcmc(y,X,se,sh,wq,t4=True),'A check: long tails'); show(mcmc(y,design(e,False)[:,:3],se,sh,wq),'A check: no irradiation')
    for ro in (1.5,1.75,2.0,2.27,2.7,3.2): show(mcmc(y,X,se,loga(R.opaque(ro)),wq,n=12000),'A opaque ring to %.2f'%ro)
    # made-up populations
    c=np.median(o[:,2:],0); s=np.exp(np.median(o[:,1])); rng=np.random.default_rng(5); qf=np.linspace(.005,.995,100); 
    for f in (0,.2,.5):
        up=[];md=[]
        for m in range(40):
            r=X@c+np.hypot(s,se)*rng.normal(size=len(y)); ring=rng.random(len(y))<f; qi=rng.choice(len(wq),size=len(y),p=wq); r=r+ring*np.interp(F.QS[qi]+rng.uniform(-.05,.05,len(y)),F.QS,sh); g=mcmc(r,X,se,sh,wq,n=7000,seed=m)[:,0]; up.append(np.percentile(g,95)); md.append(np.median(g))
        print('mock f=%.1f: median of medians %.3f, 95%% limit above truth in %d of 40, median limit %.3f'%(f,np.median(md),(np.array(up)>=f).sum(),np.median(up)),flush=True)
