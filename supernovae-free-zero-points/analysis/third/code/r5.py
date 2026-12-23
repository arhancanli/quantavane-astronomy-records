# joint covariance between the DES list and the other telescopes, taken from Pantheon+'s own matrix, largest admissible correlation kept
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from refl import *; import time; t0=time.time(); say=lambda *a:print(*a,flush=True)
D=load('dov'); Q=load('pp'); nd=D['g']==10; nq=Q['g']!=10; g=Q['g']; T=g.copy()
for v,k in((15,[15,150]),(61,[61,62,63,64,65,66]),(51,[51,57]),(100,[100,101,106])): T[np.isin(g,k)]=v
p1=Post('spa',1); p0=Post('spa',0); d1=Post('desi',1); d0=Post('desi',0); S2=lambda s:'spa %+.2f desi %+.2f'%(score(p1,p0,s),score(d1,d0,s))
pd=np.where(~nq)[0]; zo=Q['z'][pd]; zi=D['z'][nd]
for width in(.05,.1):
    w=np.exp(-.5*((zi[:,None]-zo[None])/width)**2); w/=w.sum(1,keepdims=True); X=w@Q['C'][np.ix_(pd,np.where(nq)[0])]
    C1=D['C'][np.ix_(nd,nd)]; C2=Q['C'][np.ix_(nq,nq)]; L1=np.linalg.cholesky(C1); L2=np.linalg.cholesky(C2); M=sl.solve_triangular(L1,X,lower=True); M=sl.solve_triangular(L2,M.T,lower=True).T; e_,v_=np.linalg.eigh(M.T@M); o_=np.argsort(-e_)[:15]; s=np.sqrt(np.clip(e_[o_],0,None)); v=v_[:,o_].T; u=(M@v.T)/s; say('orthogonality',np.abs(u.T@u-np.eye(15)).max(),'share of the cross matrix kept %.4f'%((s**2).sum()/np.sum(M**2))); say('smoothing',width,'largest canonical correlations',np.round(s[:8],2))
    for f,cl in((0,1),(.5,.8),(.7,.9),(1.,.6),(1.,.9),(1.,.97)):
        Kk=(u*np.minimum(f*s,cl))@v; Lc=np.linalg.cholesky(np.eye(len(C2))-Kk.T@Kk); n1,n2=len(C1),len(C2); LL=np.zeros((n1+n2,)*2); LL[:n1,:n1]=L1; LL[n1:,:n1]=L2@Kk.T; LL[n1:,n1:]=L2@Lc; LL=np.tril(LL); a=[]
        chk=np.abs((LL@LL.T)[:n1,n1:]-L1@Kk@L2.T).max()
        for l in(g,T):
            zz=np.r_[D['z'][nd],Q['z'][nq]]; zh=np.r_[D['zh'][nd],Q['zh'][nq]]; mu=np.r_[D['mu'][nd],Q['mu'][nq]]; Z=onehot(np.r_[10*np.ones(n1,int),l[nq]]); old=np.linalg.cholesky; np.linalg.cholesky=lambda *q,**k:LL
            try: a.append(S2(SN(zz,zh,mu,np.eye(2),Z)))
            finally: np.linalg.cholesky=old
        say('  factor %.1f clip %.2f (check %.0e): codes %s | real telescopes %s'%(f,cl,chk,*a))
# the same question inside single published lists with their complete matrices
Td=D['g'].copy(); Td[np.isin(Td,[61,62,63,64,65,66])]=61
say('Dovekie list, complete matrix, by code',S2(mk(D,None,D['g'])),'CfA joined',S2(mk(D,None,Td)))
C=D['C']*(D['g'][:,None]==D['g'][None]); say('Dovekie list, no covariance between codes',S2(mk(dict(D,C=C),None,D['g'])))
C=Q['C']*(T[:,None]==T[None]); say('Pantheon+ real telescopes, complete',S2(mk(Q,None,T)),'no covariance between telescopes',S2(mk(dict(Q,C=C),None,T)))
C=Q['C'].copy(); C[np.ix_(~nq,nq)]=0; C[np.ix_(nq,~nq)]=0; say('Pantheon+ no covariance DES-others: codes',S2(mk(dict(Q,C=C),None,g)),'real',S2(mk(dict(Q,C=C),None,T)))
# statistical part only (diagonal)
Ds=dict(D,C=np.diag(D['err']**2)); Qs=dict(Q,C=np.diag(np.diag(Q['C']))); say('diagonal errors only: DES',S2(mk(Ds,nd)),'others by code',S2(mk(Qs,nq,g)),'others real',S2(mk(Qs,nq,T)),'PS1+Foundation',S2(mk(Qs,np.isin(g,[15,150]))))
for k,nm in((15,'PS1+Foundation'),(1,'SDSS'),(4,'SNLS')): 
    for hi in(.3,.45,.7): say('%s z<%.2f n %d %s'%(nm,hi,((T==k)&(Q['z']<hi)).sum(),S2(mk(Q,(T==k)&(Q['z']<hi)))),end=' ' ) if 0 else say('%s z<%.2f n %d %s'%(nm,hi,((T==k)&(Q['z']<hi)).sum(),S2(mk(Q,(T==k)&(Q['z']<hi)))))
say('RESULT r5 done %.0f s'%(time.time()-t0))
