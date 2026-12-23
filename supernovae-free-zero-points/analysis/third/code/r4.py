# full-CMB emulation, leave-one-out prediction, information criteria
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from refl import *; import time; t0=time.time(); say=lambda *a:print(*a,flush=True)
D=load('dov'); Q=load('pp'); nd=D['g']==10; nq=Q['g']!=10; g=Q['g']; T=g.copy()
for v,k in((15,[15,150]),(61,[61,62,63,64,65,66]),(51,[51,57]),(100,[100,101,106])): T[np.isin(g,k)]=v
A=Sum(mk(D,nd),mk(Q,nq,g)); AT=Sum(mk(D,nd),mk(Q,nq,T)); pp=mk(Q); E=load('des5'); d5=mk(E); u3=mk(load('un3'))
say('target, full CMB: DESI+CMB dchi2 12.5, +Pantheon+ 10.7, +Union3 17.4, +DES five-year 21.0; w0 -0.42+-0.21 wa -1.75+-0.58; constant: matter 0.3027+-0.0036')
m0,C0=CMB['desi']
for mean,sd in((.14208,.00122),(.14208,.0008),(.1425,.0010),(.1428,.0010),(.1430,.0010),(.1428,.0007)):
    m=m0.copy(); m[2]=mean; C=C0.copy(); f=sd/np.sqrt(C0[2,2]); C[2,:]*=f; C[:,2]*=f; m[1]+=C0[1,2]/C0[2,2]*(mean-m0[2]); pr=(m,C); d=[best(pr,s,0) for s in(None,pp,u3,d5)]; e=[best(pr,s,1) for s in(None,pp,u3,d5)]; p1=Post(pr,1); p0=Post(pr,0); a,b=p1.mean(); h=(d[0][1][2]/100)**2
    say('omega_bc %.5f +- %.5f: dchi2 alone %.1f +PP %.1f +Un3 %.1f +DES5 %.1f | matter(constant) %.4f | w0 %.2f+-%.2f wa %.2f+-%.2f | S codes %+.2f real telescopes %+.2f'%(mean,sd,*[x[0]-y[0] for x,y in zip(d,e)],(d[0][1][1]+.00064)/h,a[0],b[0],a[1],b[1],score(p1,p0,A),score(p1,p0,AT)))
# leave-one-out over supernovae: each one foreseen from DESI+CMB and all other supernovae
p1=Post('spa',1); p0=Post('spa',0)
def loo(parts,sn):
    out=[]
    for p in(p1,p0):
        lp=p.lw-p.lnZ+sn.lnL(p.x); lp-=lse(lp); k=lp>lp.max()-14; w=np.exp(lp[k]); w/=w.sum(); x=p.x[k]; el=[]
        for d,sel,lab in parts:
            s=mk(d,sel,lab); Li=sl.solve_triangular(s.L,np.eye(s.n),lower=True); I=Li.T@Li; Zg=I@s.Z; Pm=I-Zg@np.linalg.solve(s.Z.T@Zg,Zg.T); dg=np.diag(Pm).copy(); good=dg>1e-6*np.diag(I); gy=Pm@s.y; gW=Pm@s.W; res=np.full(s.n,np.nan)
            for i in range(0,s.n,100):
                r=gy[i:i+100,None]-gW[i:i+100]@x.T; l=-.5*r*r/dg[i:i+100,None]+.5*np.log(np.maximum(dg[i:i+100,None],1e-12)/2/np.pi); mm=(-l).max(1,keepdims=True); res[i:i+100]=-(mm[:,0]+np.log((np.exp(-l-mm)*w).sum(1)))
            res[~good]=np.nan; el.append(res)
        out.append(np.concatenate(el)); dev=-2*sn.lnL(x); mx=(w@p.P[k]); say('   kept nodes',k.sum(),'mean deviance %.2f'%(w@dev))
    q=out[0]-out[1]; q=q[np.isfinite(q)]; return q.sum(),np.sqrt(len(q))*q.std(),len(q)
for nm,sn,parts in(('codes',A,[(D,nd,0*D['g']),(Q,nq,g)]),('real telescopes',AT,[(D,nd,0*D['g']),(Q,nq,T)])): say('LOO %-16s sum of ln p(changing)-ln p(constant) over single supernovae: %+.2f +- %.2f (n %d)'%(nm,*loo(parts,sn)))
# leave one telescope out: foreseen from DESI+CMB and all other telescopes
tot=0
for k in [10]+sorted(set(T[nq])):
    sel=nq if k==10 else nq&(T!=k); rest=mk(Q,sel,T) if k==10 else Sum(mk(D,nd),mk(Q,sel,T)); d=score(p1,p0,AT)-score(p1,p0,rest); tot+=d; say('GROUP LOO telescope %3d: %+.2f'%(k,d))
say('sum %+.2f'%tot); say('ln B(changing:constant), DESI flat box: DESI+CMB %.2f, + supernovae by code %.2f, real telescopes %.2f'%(p1.lnZ-p0.lnZ,p1.lnZ-p0.lnZ+score(p1,p0,A),p1.lnZ-p0.lnZ+score(p1,p0,AT)))
say('RESULT r4 done %.0f s'%(time.time()-t0))
