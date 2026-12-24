"""Referee: object-days of the synthetic near-Earth population and of interstellar objects in the cells of ref_neo.py. argv: base kind(neo|iso) list-of-H"""
import sys; import importlib.util as iu, numpy as np, time
B=sys.argv[1]; sp=iu.spec_from_file_location('ref_neo',B+'/code/ref_neo.py'); N=iu.module_from_spec(sp); sp.loader.exec_module(N)
K,GM=N.K,N.GM; T0=2460676.5; t0=time.time(); rng=np.random.default_rng(2026)
def pack(J,D,C): return [np.concatenate(x) if x else np.zeros(0) for x in (J,D,C)]
def neo(lo,hi,n,days=720,hist=False):
    "template orbits: the nearly complete known asteroids with H<18.3"
    import re
    T=np.array([[float(x) for x in (r[1],r[2],r[3],r[4],r[5])] for r in N.rows if r[8] and float(r[8])<18.3 and r[1] and float(r[1])<.98]); j=rng.integers(0,len(T),n); e,a,i,O,w=T[j].T; i,O,w=map(np.radians,(i,O,w)); O=O+rng.normal(0,.3,n)
    s=np.log(10)*SL(lo); H=lo+np.log(1+rng.random(n)*(np.exp(s*(hi-lo))-1))/s; P,Q=N.frame(i,O,w); nn=K/a**1.5; M0=rng.random(n)*2*np.pi; dm=10**((22.6-lo)/5)   # farthest useful distance (r D < dm)
    out=([],[],[]); ds=np.arange(-3600,0,5) if hist else np.arange(days)
    for d in ds:
        E=N.kep(M0+nn*d,e,12); rr=a*(1-e*np.cos(E)); X=(a*(np.cos(E)-e))[:,None]*P+(a*np.sqrt(1-e*e)*np.sin(E))[:,None]*Q; Er=N.planet('E',T0+d)
        k=np.nonzero((rr*np.linalg.norm(X-Er,axis=1)<dm)&(rr>.9))[0]
        if not len(k): continue
        Ek=E[k]; V=(-a[k]**2*nn[k]/rr[k]*np.sin(Ek))[:,None]*P[k]+(a[k]**2*nn[k]/rr[k]*np.sqrt(1-e[k]**2)*np.cos(Ek))[:,None]*Q[k]
        v,om,el,dec,D=N.look(X[k],V,H[k],np.full(len(k),T0+d)); ok,c1,ce,cd=N.cells(v,om,el,dec); q=np.nonzero(ok)[0]; out[0].append(k[q]); out[1].append(np.full(len(q),d)); out[2].append(c1[q]*N.ne*N.nd+ce[q]*N.nd+cd[q])
    return pack(*out)
SL=lambda h: float(np.interp(h,[17,19,22,23,25,28],[.40,.30,.38,.42,.47,.50]))
KIN=dict(G=((31,23,16),(10,15,7)),young=((12,11,9),(10,11,7)),M=((38,26,20),(10,18,7)))
G2E=np.array([[-.0548755604,-.8734370902,-.4838350155],[.4941094279,-.4448296300,.7469822445],[-.8676661490,-.1980763734,.4559837762]])   # galactic -> equatorial, rows = U,V,W axes
def iso(H,n,kin='G'):
    """steady stream. each object: entry direction and speed from the local stars, aim point uniform in a disc that reaches the largest useful distance; time of perihelion uniform over the year; followed day by day"""
    s,sun=KIN[kin]; v=(rng.normal(size=(6*n,3))*s-np.array(sun,float))@G2E; c,sn=np.cos(N.ob),np.sin(N.ob); v=np.stack([v[:,0],c*v[:,1]+sn*v[:,2],-sn*v[:,1]+c*v[:,2]],1)/1731.4568; sp=np.linalg.norm(v,axis=1)
    x=np.linspace(1.01,45,8000); g=H+5*np.log10(x*(x-1+1e-3)); R=max(1.1,x[g<22.6].max() if (g<22.6).any() else 1.1); b2=R*R+2*GM*R/sp**2; W=np.pi*sp*b2; flux=W.mean()*365.25; j=rng.choice(6*n,n,p=W/W.sum()); v,sp,b2=v[j],sp[j],b2[j]
    b=np.sqrt(b2*rng.random(n)); u=v/sp[:,None]; z=rng.normal(size=(n,3)); z-=(z*u).sum(1)[:,None]*u; z/=np.linalg.norm(z,axis=1)[:,None]
    a=GM/sp**2; e=np.sqrt(1+(b/a)**2); nn=np.sqrt(GM/a**3); th=np.arccos(1/e)   # incoming asymptote; x axis P to perihelion
    # incoming velocity u = (P + S b/a)/e  with position offset z b : solve P,S
    P=(u+(b/a)[:,None]*z)/e[:,None]; S=((b/a)[:,None]*u-z)/e[:,None]
    ch=np.maximum((R/a+1)/e,1); F=np.arccosh(ch); tm=(e*np.sinh(F)-F)/nn; tp=T0+rng.random(n)*365.25; out=([],[],[]); m=int(tm.max())+1; st=1 if m<900 else 2
    for d in range(-m,m+1,st):
        k=np.nonzero(abs(d)<tm)[0]
        if not len(k): continue
        Mh=nn[k]*d; ek=e[k]; F=np.arcsinh(Mh/ek); F=np.sign(Mh)*np.where(abs(Mh)<6*ek,np.minimum(np.cbrt(6*abs(Mh)),abs(F)+1.5),np.log(2*abs(Mh)/ek+1.8))
        for _ in range(25): F=F-(ek*np.sinh(F)-F-Mh)/(ek*np.cosh(F)-1)
        ak=a[k]; r=ak*(ek*np.cosh(F)-1); X=(ak*(ek-np.cosh(F)))[:,None]*P[k]+(ak*np.sqrt(ek**2-1)*np.sinh(F))[:,None]*S[k]; Fd=nn[k]*ak/r
        V=(-ak*np.sinh(F)*Fd)[:,None]*P[k]+(ak*np.sqrt(ek**2-1)*np.cosh(F)*Fd)[:,None]*S[k]
        q,om,el,dec,D=N.look(X,V,np.full(len(k),H),tp[k]+d); ok,c1,ce,cd=N.cells(q,om,el,dec); i=np.nonzero(ok)[0]
        out[0].append(k[i]); out[1].append(np.full(len(i),d)); out[2].append(c1[i]*N.ne*N.nd+ce[i]*N.nd+cd[i])
    return pack(*out)+[flux/n,st,R]
if __name__=='__main__':
    if sys.argv[2]=='neo':
        for a in sys.argv[3:]:
            lo,hi,n,h=a.split(','); lo,hi=float(lo),float(hi); J,D,C=neo(lo,hi,int(n),hist=h=='1'); np.savez(B+'/data/neo_%g_%g%s.npz'%(lo,hi,'_hist' if h=='1' else ''),J=J.astype('i4'),D=D.astype('i2'),C=C.astype('i2'),n=int(n)); print('neo',a,'object-days in cells',len(J),'objects',len(np.unique(J)),'%.0f s'%(time.time()-t0),flush=True)
    else:
        for a in sys.argv[3:]:
            H,n,kin=a.split(','); J,D,C,w,st,R=iso(float(H),int(n),kin); np.savez(B+'/data/iso_%s_%g.npz'%(kin,float(H)),J=J.astype('i4'),D=D.astype('i2'),C=C.astype('i2'),w=w,st=st,n=int(n)); print('iso',a,'R %.1f au, object-days in cells %d, objects %d, all seen: %.3g a year per au^-3, %.0f s'%(R,len(J),len(np.unique(J)),w*len(np.unique(J)),time.time()-t0),flush=True)
