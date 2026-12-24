"""Stage 2 of RULE.md: adds the line-of-sight speeds. Same code base as program A."""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, midbh_fit as F
from midbh_fit import *
VS=232.99; es=1.5
def losreal(mode):
    st=[(532867,286.05-VS,23.51*es),(1422379,148.29-VS,5.43*es),(476492,190.53-VS,10.49*es),(476467,-0.3,4.0)]
    w1,w2=1/2.7**2,1/6.76**2; mE=(28.9*w1+(238.81-VS)*w2)/(w1+w2); sE=(w1+w2)**-.5; chi=abs(28.9-(238.81-VS))/np.hypot(2.7,6.76)
    st.append((509644,mE,sE*max(1,chi))); return st
if __name__=='__main__':
    t0=time.time(); S,B,q=sets(); ID,x,y,v,e=load('P1'); c=np.hypot(x,y)<10; ID=ID[c]
    pick=[0]+[i for i,s in enumerate(S) if s[0].startswith('MOCK_point')][:10]+[i for i,s in enumerate(S) if s[0].startswith('MOCK_swarm')][:6]; PK=os.environ.get('MB_PICK'); pick=[0] if PK=='real' else [i for i,s in enumerate(S) if s[0].startswith('MOCK_big')] if PK=='big' else pick; T=[S[i] for i in pick]; C=counts(T); nS,nO=len(T),len(off); los=[]
    for s in T:
        if s[5] is None: L=[(s[1][k],s[2][k],s[3][k],vz,ez) for i,vz,ez in losreal(0) for k in np.where(ID==i)[0]]; print('real stars with a line-of-sight speed',len(L))
        else: k=np.where((s[3]>62)&(s[3]<250)&(np.hypot(s[1],s[2])<3))[0][:5]; ez=np.array([35.,8.,16.,8.,4.])[:len(k)]; L=[(s[1][j],s[2][j],s[3][j],s[5][j]+rng.normal()*z_,z_) for j,z_ in zip(k,ez)]
        los.append(L)
    lam=[(0.,1e-4)]+[(M,a) for M in Ms for a in As]; Pf=np.full((nS,2,3,len(lam)),-1e30); best=np.full(nS,-1e30); arg=np.zeros((nS,3,len(lam),2),int); Rq=np.array([.01,.05,.1,.2,.3,.45,.6,.8,1.,1.3,1.7,2.2,2.8,3.5,4.5]); nz=[(v_,w_,p_,A_) for v_ in VE for w_ in W0 for p_ in PS for A_ in AA]; key=None
    for i,(v_,w_,p_,A_) in enumerate(nz):
        if (v_,w_)!=key: cl=Cl(v_,w_); key=(v_,w_)
        cl.setF(p_,A_)
        for im,mx in enumerate(Mext):
            Pm=np.stack([probs(cl,M,a,mx,B,q) for M,a in lam]).astype(np.float32); L=(C@np.log(np.maximum(Pm,1e-12)).T).reshape(nS,nO,-1)+lp[None,:,None]
            for s in range(nS):
                m=L[s].max(0); best[s]=max(best[s],m.max()); Pf[s,0,im]=np.maximum(Pf[s,0,im],m)
                for l in np.where(m>best[s]-float(os.environ.get('MB_DEEP','9')))[0]:
                    M,a=lam[l]; add=np.zeros(nO)
                    for (X,Y,V,vz,ez) in los[s]:
                        pp=cl.pz(M,a,mx,Rq,V,vz,ez); pg=np.interp(np.hypot(X-off[:,0],Y-off[:,1]),Rq,pp); add+=np.log(.99*pg+.01/400)
                    t=(L[s][:,l]+add); 
                    if t.max()>Pf[s,1,im,l]: Pf[s,1,im,l]=t.max(); arg[s,im,l]=(i,t.argmax())
        if i%24==23 or i==len(nz)-1: np.savez(b+'results/stage2%s.npz'%TAG,Pf=Pf,arg=arg,names=[s[0] for s in T],lam=np.array(lam),nz=np.array(nz),off=off,done=i+1); print(i+1,'%.0f s'%(time.time()-t0),flush=True)
    print('RESULT stage2 done %.0f s'%(time.time()-t0))
