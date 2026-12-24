"""Star + gas, e and b together (RULE.md, 'Star'). Works on the output of rocky_lc.py."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, rocky_tmpl as TT
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
class J:
    def __init__(s,R,mode='joint',sel=None,ell=None):
        """mode joint | e | b ; sel = list of visits kept"""
        e,b=list(R['e']),list(R['b']); ne=len(e); De,Db=R['D'][:,:ne],R['D'][:,ne:]; rat=np.median(De.mean(0))/np.median(Db.mean(0)) if len(b) else 1.; idx=[];kind=[];vis=[]
        for i,v in enumerate(e):
            if mode!='b' and (sel is None or v in sel): idx.append(i);kind.append(0);vis.append(v)
        for i,v in enumerate(b):
            if mode!='e' and (sel is None or v in sel): idx.append(ne+i);kind.append(1);vis.append(v)
        sc=np.where(np.array(kind)==1,rat,1.); s.kind=np.array(kind); s.vis=np.array(vis); s.wl=R['wl']; nc=len(s.wl); nt=len(idx); s.nc,s.nt=nc,nt; s.mode=mode; s.fixell=ell
        s.y=(R['D'][:,idx]*sc).T.ravel()   # order transit, channel
        N=np.zeros((nt,nc,nt,nc)); 
        for c in range(nc): N[:,c,:,c]=R['C'][c][np.ix_(idx,idx)]*sc[:,None]*sc[None]
        s.N=N.reshape(nt*nc,nt*nc); s.L=np.log(s.wl); s.same=(s.vis[:,None]==s.vis[None]).astype(float); I=np.eye(nt); s.off=np.kron(I,np.ones((nc,nc)))*1e6; s.y=s.y-np.repeat(s.y.reshape(nt,nc).mean(1),nc)
    def tv(s,t): return np.kron((s.kind==(1 if s.mode=='b' else 0)).astype(float),t-t.mean())
    def cov(s,q):
        P,V,D,l,f=np.exp(q); k=np.exp(-(s.L[:,None]-s.L[None])**2/(2*l*l)); I=np.eye(s.nt); A=(P*P*np.ones((s.nt,s.nt))+V*V*s.same+D*D*I) if s.mode=='joint' else V*V*I
        return np.kron(A,k)+f*f*s.N+s.off
    def full(s,p):
        p=np.asarray(p,float); 
        if s.mode=='joint': P,V,D,l,f=p
        else: V,l,f=p; P=D=-20
        l=np.clip(l,np.log(.05),0.) if s.fixell is None else np.log(s.fixell); return np.array([min(P,8),min(V,8),min(D,8),l,max(f,0)])
    def nll(s,p,B):
        try: c=cho_factor(s.cov(s.full(p)),lower=True)
        except np.linalg.LinAlgError: return 1e10
        x=cho_solve(c,np.c_[s.y,B]); a=B.T@x[:,1:]; g=B.T@x[:,0]; pen=.5*sum((min(0,v+1))**2 for v in p)*1e-3; return .5*(s.y@x[:,0]-g@np.linalg.solve(a,g))+np.log(np.diag(c[0])).sum()+pen
    def hyper(s,B,st=None):
        best=None
        for l0 in (.12,.4):
            x0=[np.log(50),np.log(80),np.log(30),np.log(l0),.1] if s.mode=='joint' else [np.log(80),np.log(l0),.1]; r=minimize(s.nll,x0,args=(B,),method='Nelder-Mead',options=dict(maxiter=220,xatol=.02,fatol=.02))
            if best is None or r.fun<best.fun: best=r
        s.q=s.full(best.x); s.c=cho_factor(s.cov(s.q),lower=True); s.Ky=cho_solve(s.c,s.y); return np.exp(s.q)
    def amp(s,T):
        B=np.array([s.tv(t) for t in T]).T; KB=cho_solve(s.c,B); d=(B*KB).sum(0); return (KB.T@s.y)/d,1/np.sqrt(d),KB
    def ampo(s,T,O):
        """amplitude of each template T[i] with the templates O[i] (other gases) free as well"""
        A=[];S=[]
        for t,o in zip(T,O):
            B=np.array([s.tv(q) for q in [t]+list(o)]).T; KB=cho_solve(s.c,B); C=np.linalg.inv(B.T@KB); a=C@(KB.T@s.y); A.append(a[0]); S.append(np.sqrt(C[0,0]))
        return np.array(A),np.array(S)
def basis3(nm,t): f=lambda k:[tuple(q)==k for q in nm].index(True); return [t[f(('CO2',.01,1.))],t[f(('CH4',.06,1.5))],t[f(('H2O',1e-3,1.))]]
