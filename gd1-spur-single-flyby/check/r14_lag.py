import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from r3_modelA import *
def auth2(x,dtf,N=600):
    xe=w[:3]*kpc; ve=w[3:]/KMS*1e3; xe,ve=xe.copy(),ve.copy(); pp=np.array([225e3,1.,0]); pe=np.array([10**x[5]*Ms,x[6]*kpc*1e-3,0,0,0]); O=[np.zeros(N) for _ in range(7)]; f=a.abinit_interaction; f(P(xe),P(ve),.5*Myr,dtf*Myr,x[0]*1e3*Myr,10*Myr,56*Myr,x[7]*Myr,N,P(pp),3,P(pe),2,x[1]*kpc*1e-3,x[2]*kpc*1e-3,x[3]*1e3,x[4]*1e3,*[P(o) for o in O]); W=np.c_[O[0]/kpc,O[1]/kpc,O[2]/kpc,O[3]*1e-3*KMS,O[4]*1e-3*KMS,O[5]*1e-3*KMS]; return fromg(S,W),O[6]
auth(A,N=50)
for dt in(.05,.02,.005): g,e=auth2(A,dt); o,t=offs(g,e,np.array([-33.]),(3,92)); print("authors' routine, model A, fine step",dt,'Myr: along at -33 %.3f across %.3f reach %.1f'%(o[2][0],o[3][0],t))
for dt in(.05,.01): g,e,s=run(S,w,LOG,A,600,56.,10.,dt,.5); o,t=offs(g,e,np.array([-33.]),(3,92)); print('my routine, step',dt,'along %.3f across %.3f reach %.1f'%(o[2][0],o[3][0],t))
T=np.array([l.split() for l in open(L+'/data/spur_stars_dr4.txt')],float); m=T[:,8]>.5; print("lane's 32 stars: P>0.5",m.sum(),' of them closer than 0.45 deg to the stream',(m&(T[:,2]<.45)).sum(),' closer than 0.62',(m&(T[:,2]<.62)).sum()); u=m&(T[:,2]>=.62); w_=1/(T[u,6]**2+.1**2); print('   their mean without those: %+.3f +- %.3f'%((T[u,4]*w_).sum()/w_.sum(),w_.sum()**-.5))
