"""Third program, part 1. Orbits of the second program (check2/code), here with the place on the sky, the night and the direction of motion of every
object-day kept, so that real pointings can be laid over them. argv: folder of the second program, own folder"""
import sys,time,os,numpy as np; B2,W=sys.argv[1],sys.argv[2]; sys.argv=['x',B2]; sys.path.insert(0,B2+'/code'); import ref_neo as N0, ref_sim as S; N=S.N
t0=time.time(); T0=S.T0; look0,cells0=N.look,N.cells; last={}; rec=[]
def look(X,Vv,H,jd):
    r=look0(X,Vv,H,jd); jd=np.asarray(jd); E=N.planet('E',jd); Ev=(N.planet('E',jd+.05)-N.planet('E',jd-.05))/.1; g=X-E; D=np.linalg.norm(g,axis=1); u=g/D[:,None]; w=(Vv-Ev)/D[:,None]; w=w-(w*u).sum(1)[:,None]*u
    lam=np.arctan2(u[:,1],u[:,0]); b=np.arcsin(np.clip(u[:,2],-1,1)); opp=np.arctan2(E[:,1],E[:,0]); dl=np.degrees((lam-opp+np.pi)%(2*np.pi)-np.pi)
    el=-np.sin(lam)*w[:,0]+np.cos(lam)*w[:,1]; eb=-np.sin(b)*(np.cos(lam)*w[:,0]+np.sin(lam)*w[:,1])+np.cos(b)*w[:,2]
    y=u[:,1]*np.cos(N.ob)-u[:,2]*np.sin(N.ob); ra=np.degrees(np.arctan2(y,u[:,0]))%360
    last['x']=(r[0],r[1],ra,r[3],np.floor(jd-T0+1e-6)%365,dl,np.degrees(b),np.degrees(el),np.degrees(eb)); return r
def cells(*a):
    r=cells0(*a); ok=r[0]; rec.append(np.stack([np.asarray(x)[ok] for x in last['x']],1).astype('f4')); return r
N.look,N.cells=look,cells
def save(nm,J,D,C,n,**k):
    X=np.concatenate(rec) if rec else np.zeros((0,9),'f4'); assert len(X)==len(J); np.savez(W+'/data/'+nm+'.npz',J=J.astype('i4'),D=D.astype('i2'),C=C.astype('i2'),X=X,n=n,**k); print(nm,'rows',len(J),'objects',len(np.unique(J)),'%.0f s'%(time.time()-t0),flush=True); rec.clear()
def belt(n=120000,seed=4):
    "main belt: a 2.1 to 3.3 au, e Rayleigh 0.12, i Rayleigh 8 degrees; region of motion (sky place, two rates) that holds 98 percent of it"
    r=np.random.default_rng(seed); a=r.uniform(2.1,3.3,n); e=np.minimum(r.rayleigh(.12,n),.4); i=np.radians(np.minimum(r.rayleigh(8,n),35)); P,Q=N.frame(i,r.random(n)*2*np.pi,r.random(n)*2*np.pi); nn=N.K/a**1.5; M=r.random(n)*2*np.pi; H=np.zeros(())
    for d in range(0,360,30):
        E=N.kep(M+nn*d,e,12); rr=a*(1-e*np.cos(E)); X=(a*(np.cos(E)-e))[:,None]*P+(a*np.sqrt(1-e*e)*np.sin(E))[:,None]*Q; V=(-a*a*nn/rr*np.sin(E))[:,None]*P+(a*a*nn/rr*np.sqrt(1-e*e)*np.cos(E))[:,None]*Q
        look(X,V,np.full(n,15.),np.full(n,T0+d)); H=H+np.histogramdd(feat(np.stack(last['x'],1)),bins=BB)[0]
    p=H/np.maximum(H.sum((2,3),keepdims=True),1); s=p.reshape(p.shape[0],p.shape[1],-1); o=np.argsort(-s,2); cs=np.cumsum(np.take_along_axis(s,o,2),2)-np.take_along_axis(s,o,2); T=np.zeros(s.shape,bool); np.put_along_axis(T,o,(cs<.98)&(np.take_along_axis(s,o,2)>0),2); T=T.reshape(p.shape); T&=(H.sum((2,3))>=30)[:,:,None,None]; np.savez(W+'/data/belt.npz',T=T); print('belt cells marked',T.sum(),'of',T.size,'%.0f s'%(time.time()-t0),flush=True)
BB=[np.arange(0,151,10.),np.arange(0,41,5.),np.arange(-.5,.901,.04),np.arange(0,.401,.04)]
def feat(X): return np.stack([np.abs(X[:,5]),np.abs(X[:,6]),X[:,7],np.abs(X[:,8])],1)
if __name__=='__main__':
    what=sys.argv[3:] if len(sys.argv)>3 else os.environ.get('WHAT','belt,neo,iso,real').split(',')
    if 'belt' in what: belt(); rec.clear()
    if 'real' in what:
        yr,H,good,L,jd=N.real(); V,om,el,dec,D=L; X=np.stack(last['x'],1).astype('f4'); np.savez(W+'/data/realx.npz',H=H,good=good,V=V,om=om,el=el,dec=dec,jd=jd,X=X); print('real finds',len(H),'%.0f s'%(time.time()-t0),flush=True); rec.clear()
    if 'neo' in what:
        for lo,hi,n,h in ((17,19,3000,1),(19,20,6000,1),(20,21,8000,1),(21,22,12000,1),(22,23,24000,0),(23,24,40000,0),(24,25,60000,0),(25,26,90000,0),(26,27,110000,0),(27,28,120000,0)):
            S.rng=np.random.default_rng(int(100*lo)); J,D,C=S.neo(lo,hi,n,days=365); save('n_%g'%lo,J,D,C,n)
            if h: S.rng=np.random.default_rng(int(100*lo)); J,D,C=S.neo(lo,hi,n,hist=True); save('h_%g'%lo,J,D,C,n)
    if 'iso' in what:
        for H,n in ((12,1200),(14,2500),(16,5000),(17,7000),(18,10000),(19,18000),(20,30000),(21,50000),(22.1,100000),(23,150000),(24,250000),(25,400000)):
            S.rng=np.random.default_rng(int(10*H)); J,D,C,w,st,R=S.iso(float(H),n,'G'); save('i_%g'%H,J,D,C,n,w=w,st=st)
    print('RESULT simulation done %.0f s'%(time.time()-t0),flush=True)
