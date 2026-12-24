from r_like import *; import time
S=Sun(); w=tog(S,*ORB19); th,ph=np.radians(170),np.radians(-20); A=[.495,15*np.cos(ph),15*np.sin(ph),250*np.cos(th),250*np.sin(th),np.log10(5e6),10.,29.176]
t=time.time(); g,e,sub=run(S,w,LOG,A); print('my model, seconds',round(time.time()-t,3)); 
# the authors' own compiled C routine
a=ct.CDLL('auth/auth.dylib'); D=ct.c_double; kpc=3.0856775814913673e19; Myr=3.15576e13; Ms=1.988409870698051e30
def auth(x,N=2000):
    xe=w[:3]*kpc; ve=w[3:]/KMS*1e3; xe,ve=xe.copy(),ve.copy(); pp=np.array([225e3,1.,0]); pe=np.array([10**x[5]*Ms,x[6]*kpc*1e-3,0,0,0]); O=[np.zeros(N) for _ in range(7)]
    f=a.abinit_interaction; f.argtypes=[dp,dp]+[D]*6+[ct.c_int,dp,ct.c_int,dp,ct.c_int]+[D]*4+[dp]*7; f(P(xe),P(ve),.5*Myr,.05*Myr,x[0]*1e3*Myr,10*Myr,56*Myr,x[7]*Myr,N,P(pp),3,P(pe),2,x[1]*kpc*1e-3,x[2]*kpc*1e-3,x[3]*1e3,x[4]*1e3,*[P(o) for o in O]); W=np.c_[O[0]/kpc,O[1]/kpc,O[2]/kpc,O[3]*1e-3*KMS,O[4]*1e-3*KMS,O[5]*1e-3*KMS]; return fromg(S,W),O[6]
if __name__=='__main__':
    t=time.time(); G,E=auth(A); print("authors' routine, seconds",round(time.time()-t,3)); 
    for n,(gg,ee) in dict(mine=(g,e),authors=(G,E)).items():
        l,c=lnp(gg,ee); o,top=offs(gg,ee,np.array([-36,-35,-34,-33.7,-33,-32,-31.2,-30]),(3,92)); m=loop(ee); ed=gg[0][m]; print(n,'lnL %.2f gap %.2f spur %.2f'%(l,*c),'spur reaches phi1 %.2f'%top,'\n  dphi2',o[0].round(2),'\n  ddist pc',(o[1]*1e3).round(0),'\n  dmu1',o[2].round(3),'\n  dmu2',o[3].round(3),'\n  dvr',o[4].round(2))
    s=np.argsort(g[0][~loop(e)]); print('model stream at -33: phi2,d,mu1,mu2,vr',[round(float(np.interp(-33,g[0][~loop(e)][s],c[~loop(e)][s])),3) for c in g[1:]])
