"""PROGRAM 2, written apart from iso_core.py / iso_rubin.py (nothing imported from them). Other method: objects start 200 au away on a disc across their far velocity, their paths are integrated numerically (leapfrog, Sun only), the Earth moves by JPL's mean elements, and each object in turn is laid over all nights / over Rubin's visit list.
usage: iso_second.py old|rubin H active(0/1) n [visit set]"""
import numpy as np,sys,json,math
MU=2.9591220828559e-4; KMS=86400/149597870.7; OB=math.radians(23.43928)
def unit(ra,de): ra,de=np.radians([ra,de]); return np.array([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)])
def eq2ec(v): return np.stack([v[...,0],v[...,1]*math.cos(OB)+v[...,2]*math.sin(OB),-v[...,1]*math.sin(OB)+v[...,2]*math.cos(OB)],-1)
def ec2eq(v): return np.stack([v[...,0],v[...,1]*math.cos(OB)-v[...,2]*math.sin(OB),v[...,1]*math.sin(OB)+v[...,2]*math.cos(OB)],-1)
W_=unit(192.85948,27.12825); U_=unit(266.4051,-28.936175); V_=np.cross(W_,U_)
def earth2(t):
    T=(np.asarray(t,float)-51544.5)/36525; e=0.01671123-0.00004392*T; L=100.46457166+35999.37244981*T; w=102.93768193+0.32327364*T; M=np.radians((L-w)%360); E=M+e*np.sin(M)
    for _ in range(6): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    x=1.00000261*(np.cos(E)-e); y=1.00000261*np.sqrt(1-e*e)*np.sin(E); w=np.radians(w); return np.stack([x*np.cos(w)-y*np.sin(w),x*np.sin(w)+y*np.cos(w),0*x],-1)
def step(x,v,dt):
    a=-MU*x/((x*x).sum(1)**1.5)[:,None]; v=v+a*dt/2; x=x+v*dt; a=-MU*x/((x*x).sum(1)**1.5)[:,None]; return x,v+a*dt/2
def launch(n,R,rng):
    g=rng.normal(size=(8*n,3))*[31.,23.,16.]-[10.,15.,7.]; v=eq2ec(g[:,:1]*U_+g[:,1:2]*V_+g[:,2:]*W_)*KMS; s=np.linalg.norm(v,axis=1)
    bm=1.03*np.sqrt(R*R+2*MU*R/s**2)+.02; w=s*math.pi*bm**2; k=rng.choice(8*n,n,p=w/w.sum()); per_day=w.mean()/n     # far flux through the disc, density one
    v=v[k];s=s[k];bm=bm[k]; u=v/s[:,None]; h=np.cross(u,rng.normal(size=(n,3))); h/=np.linalg.norm(h,axis=1)[:,None]; x=-200*u+h*(bm*np.sqrt(rng.random(n)))[:,None]; v=u*np.sqrt(s**2+2*MU/200)[:,None]
    act=np.ones(n,bool)                                   # fly in until 1.02 R
    for _ in range(4000):
        r=np.linalg.norm(x,axis=1); vr=(x*v).sum(1); act=(r>1.02*R)&(vr<0)
        if not act.any(): break
        sp=np.linalg.norm(v[act],axis=1); dt=np.minimum(np.maximum((r[act]-R)*.5,.01*R)/sp,40.)[:,None]; x[act],v[act]=step(x[act],v[act],dt)
    ok=np.linalg.norm(x,axis=1)<=1.021*R; return x[ok],v[ok],per_day
def track(x,v,days,sub):
    "positions once a day; small steps near the Sun"
    out=np.empty((days,len(x),3))
    for d in range(days):
        out[d]=x
        for _ in range(sub): x,v=step(x,v,1/sub)
    return out
def mag_minus_H(r,D,R,active):
    cosb=np.clip((r*r+D*D-R*R)/(2*r*D),-1,1); al=np.degrees(np.arccos(cosb))
    if active: return 5*np.log10(D)+10*np.log10(r)+.035*al
    th=np.tan(np.radians(al/2)); ph=.85*np.exp(-3.33*th**.63)+.15*np.exp(-1.87*th**1.22); return 5*np.log10(r*D)-2.5*np.log10(np.maximum(ph,1e-9))
def geom(X,t,active):
    E=earth2(t); g=X-E; D=np.sqrt((g*g).sum(-1)); r=np.sqrt((X*X).sum(-1)); R=np.sqrt((E*E).sum(-1)); el=np.degrees(np.arccos(np.clip((R*R+D*D-r*r)/(2*R*D),-1,1))); return ec2eq(g)/D[...,None],r,D,el,mag_minus_H(r,D,R,active)
def far(H,lim,active):
    r=np.arange(1.03,40,.01); ok=H+mag_minus_H(r,r-1+1e-6,np.ones_like(r),active)<lim; return r[ok].max() if ok.any() else 1.05
SUR={'PS':(1000*.6*.59/13000,21.9,(-40,90),70,45,1.2),'PSb':(1000*.6*.59/13000,21.9,(-48,90),70,45,1.2),'PS0':(1000*.6*.35*.59/13000,21.9,(-30,90),75,45,1.2),'G0':(250*.65*2.26/13000,21.3,(-25,90),70,30,2.),'G':(900*.65*2.26/13000,21.3,(-25,90),70,30,2.),
 'S':(3000*.65*2.26/15000,19.6,(-28,90),65,30,3.),'AN':(.65*.45*.7,19.4,(-45,90),60,30,4.),'AS':(.65*.45*.7,19.4,(-90,40),60,30,4.),'Z':(.6*.33*.2,20.4,(-28,90),60,30,2.)}
PH=[('before',3.5,'PS0 G0 S'),('before',3.8,'PS G0 S AN'),('after',2.2,'PS G S AN Z'),('after',2.0,'PS PSb G S AN Z'),('after',4.98,'PS PSb G S AN AS Z')]
def old(H,active,n,rng):
    R=far(H,22.3,active); x,v,w=launch(n,R,rng); days=int(min(2.6*R/.012,2600)); m=len(x); t0=59000+1461*rng.random(m); X=track(x,v,days,4 if R<4 else 2); log={s:np.zeros(m) for s in SUR}
    for i in range(m):
        t=t0[i]+np.arange(days); u,r,D,el,dm=geom(X[:,i],t,active); near=r<1.02*R
        if not near.any(): continue
        V=H+dm; de=np.degrees(np.arcsin(u[:,2])); b=np.degrees(np.arcsin(np.clip(u@W_,-1,1))); un=np.vstack([u[1:],2*u[-1]-u[-2]]); rt=np.degrees(np.linalg.norm(un-u,axis=1)); moon=((t-59000)%29.53)<8
        for s,(p,L,dl,e0,T,fw) in SUR.items():
            q=rt*T/fw/24; loss=1.25*np.log10(1+.67*q*q/(1+1.16*q)); ok=near&(de>dl[0])&(de<dl[1])&(el>e0); z=p*np.where(abs(b)<12,.4,1)*.85/(1+np.exp(np.clip((V+loss+moon-L)/.15,-60,60))); log[s][i]=np.log1p(-z[ok]).sum()
    out={'before':0.,'after':0.}
    for k,y,ss in PH: out[k]+=y*365.25*w*(1-np.exp(sum(log[s] for s in ss.split()))).sum()
    return out,m
def rubin(H,active,n,rng,which):
    z=np.load('data/%s.npz'%which); o=np.argsort(z['mjd']); T=z['mjd'][o]; ra,de=np.radians(z['ra'][o]),np.radians(z['dec'][o]); P=np.stack([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)],1); lim=z['m5'][o]-z['col'][o]; tx=z['texp'][o]; fw=z['see'][o]
    R=far(H,25.,active); x,v,w=launch(n,R,rng); days=int(min(2.6*R/.012,3400)); m=len(x); a,b=T[0]-days,T[-1]; t0=a+(b-a)*rng.random(m); X=track(x,v,days,4 if R<4 else 2); hit3=hit4=0
    for i in range(m):
        lo,hi=np.searchsorted(T,[t0[i],t0[i]+days-1.001])
        if hi<=lo: continue
        day=np.arange(days); bright=H-.25+geom(X[:,i],t0[i]+day,active)[4]<26.5      # only days on which it could be seen at all (saves nearly all the work)
        w0=np.arange(lo,hi); kk=(T[lo:hi]-t0[i]).astype(int); w0=w0[bright[kk]|bright[np.minimum(kk+1,days-1)]]
        if len(w0)<4: continue
        Tw,Pw,lw,xw,fww=T[w0],P[w0],lim[w0],tx[w0],fw[w0]; s=Tw-t0[i]; k=s.astype(int); f=(s-k)[:,None]; Y=X[k,i]*(1-f)+X[k+1,i]*f; u,r,D,el,dm=geom(Y,Tw,active); c=(u*Pw).sum(1)>math.cos(math.radians(1.75))
        if c.sum()<4: continue
        j=np.nonzero(c)[0]; Y2=X[k[j],i]*(1-f[j]-.1)+X[k[j]+1,i]*(f[j]+.1); u2=geom(Y2,Tw[j]+.1,active)[0]; rt=np.degrees(np.arcsin(np.clip(np.linalg.norm(np.cross(u2,u[j]),axis=1),0,1)))/.1; q=rt*xw[j]/fww[j]/24; M=H-.25+dm[j]+1.25*np.log10(1+.42*q*q)
        seen=rng.random(len(j))<.9/(1+np.exp(np.clip((M-lw[j])/.12,-60,60))); t=Tw[j][seen]; night=np.floor(t-.6)
        good=[g for g in np.unique(night) if (lambda y: len(y)>1 and np.any((np.diff(y)>5e-4)&(np.diff(y)<=1/16)))(t[night==g])]
        hit3+=any(good[q_+2]-good[q_]<=15 for q_ in range(len(good)-2)); hit4+=any(good[q_+3]-good[q_]<=15 for q_ in range(len(good)-3))
    W=w*(b-a); return hit3*W,hit4*W,hit3,m
if __name__=='__main__':
    kind,H,act,n=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); rng=np.random.default_rng(987+int(10*H)+act)
    if kind=='old': o,m=old(H,act,n,rng); print('program 2 old surveys H %.1f active %d: before 1I %.3g, after %.3g au^3 (%d objects)'%(H,act,o['before'],o['after'],m))
    else: r=rubin(H,act,n,rng,sys.argv[5]); print('program 2 Rubin %s H %.1f active %d: three nights %.3g, four nights %.3g (%d of %d)'%(sys.argv[5],H,act,*r))
