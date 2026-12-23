"""How much does each of the 60 planets carry the limit? The size test of the third program is repeated 60 times, each time without one planet (same draws, new weights). Optional: a table with other radii and masses."""
import os,sys,math,json; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
from third_size import *; H=os.path.dirname(os.path.abspath(__file__))
def run(S,C,n=4000,D=None):
    y,se=yz(S); X=dm(S); yc,sc=yz(C); Xc=dm(C); N=len(S); D=gain(dirs(),SAT) if D is None else D
    Y=np.r_[y,yc]; XX=np.r_[X,Xc]; SS=np.r_[se,sc]; k=XX.shape[1]
    def parts(T):
        s=np.sqrt(np.exp(2*T[:,k])[:,None]+SS[None,:]**2); r=Y[None,:]-T[:,:k]@XX.T; l0=-.5*(r/s)**2-np.log(s); d=np.empty((len(T),N))
        for i in range(N): d[:,i]=np.exp(np.clip(np.log(np.exp(-.5*((r[:,i,None]-D[None,:])/s[:,i,None])**2).mean(1)+1e-300)+.5*(r[:,i]/s[:,i])**2,-600,600))
        return l0,d,np.where((T[:,k]>math.log(.01))&(T[:,k]<math.log(.4)),0.,-1e9)
    def nl(t,f): l0,d,p=parts(t[None,:]); return -(l0.sum()+np.log(1-f+f*d+1e-300).sum()+p[0])
    c0=np.linalg.lstsq(XX,Y,rcond=None)[0]; M=[]
    for f in (0,.05,.15,.4):
        b=minimize(nl,np.r_[c0,-2.4],args=(f,),method='BFGS',options=dict(maxiter=60)); V=b.hess_inv; V=(V+V.T)/2+1e-7*np.eye(k+1); M.append((b.x,np.linalg.cholesky(V*1.6)))
    T=np.concatenate([m+(rng.normal(size=(n,k+1))*np.sqrt(5/rng.chisquare(5,n))[:,None])@L.T for m,L in M]); q=[]
    for m,L in M: u=np.linalg.solve(L,(T-m).T); q.append(-.5*(5+k+1)*np.log1p((u**2).sum(0)/5)-np.log(np.diag(L)).sum())
    l0,d,p=parts(T); b=l0.sum(1)+p-lse(np.array(q),0); g=np.linspace(0,1,501); u95=lambda LL:(lambda c:float(np.interp(.95,c,g)))((lambda P:(np.cumsum(P)-P/2)/P.sum())(np.exp(LL-LL.max())))
    A=np.empty(len(g)); W=np.empty((N,len(g)))
    for j,f in enumerate(g):
        t=np.log(1-f+f*d); v=b+t.sum(1); A[j]=lse(v,0); W[:,j]=lse(v[None,:]-l0[:,:N].T-t.T,1)
    a=u95(A); o=[u95(W[i]) for i in range(N)]
    w=b-b.max(); w=np.exp(w); w/=w.sum(); db=(w[:,None]*d).sum(0); c=(w[:,None]*T).sum(0); sd=np.sqrt(math.exp(2*c[k])+se**2); return a,o,db,(y-X@c[:k])/sd,c,(w[:,None]*T[:,k]).sum()
if __name__=='__main__':
    a,o,db,z,c,_=run(A.S,A.C); print('limit with all 60: %.4f | relation'%a,np.round(c,4)); i=np.argsort(-np.array(o))
    for t,I in (('most influential, limit without it',i[:14]),('limit falls most without it',i[::-1][:6])): print(t); [print('  %-20s limit %.4f Bayes %.3f z %.2f R %.3f M %.2f er %.3f'%(A.S[k]['name'],o[k],db[k],z[k],A.S[k]['R'],A.S[k]['M'],A.S[k]['er'])) for k in I]
    json.dump([dict(name=A.S[k]['name'],lim=o[k],B=float(db[k]),z=float(z[k])) for k in range(60)],open(H+'/../data/influence.json','w')); print('RESULT influence',len(o))
