"""Own simulation of the interstellar stream by another way: no orbits followed. In a steady stream the density in phase space is conserved, f(x,v)=n g(v_inf(x,v)). Positions uniform in a ball,
velocities at random, weight from the speed far away. Compares days in sight by brightness, speed, elongation with the object-days that both earlier programs use. argv: the folder of this release"""
import sys,numpy as np; B=sys.argv[1]; sys.path.insert(0,B+'/separate_check/code'); import c4_recur as R; GM=R.K**2; KMS=1731.4568; rng=np.random.default_rng(71)
gp,gc=[np.radians(x) for x in ((192.85948,27.12825),(266.40510,-28.936175))]; un=lambda a,d:np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]); X_,Z_=un(*gc),un(*gp); Y_=np.cross(Z_,X_); c,s=np.cos(R.ob),np.sin(R.ob); ECL=np.array([[1,0,0],[0,c,s],[0,-s,c]]); M=(ECL@np.array([X_,Y_,Z_]).T).T   # rows: U,V,W axes in ecliptic coordinates
sg,sun=np.array([31.,23.,16.]),np.array([10.,15.,7.]); ne,nd=R.ne,R.nd; z=np.load(B+'/separate_check/data/recur.npz')
def dens(vk):   # vk velocity far away relative to the Sun, km/s, ecliptic -> probability per (km/s)^3
    u=vk@M.T+sun; return np.exp(-.5*((u/sg)**2).sum(1))/((2*np.pi)**1.5*sg.prod())
for H,Rm in ((14.,9.6),(17.,5.1),(19.,3.35),(20.,2.65),(22.1,1.75)):
    tot=np.zeros((R.nv*R.no,ne,nd)); N=6; n=400000; sq=[]
    for _ in range(N):
        x=rng.normal(size=(n,3)); x*=(Rm*rng.random(n)**(1/3)/np.linalg.norm(x,axis=1))[:,None]; r=np.linalg.norm(x,axis=1); so=150*rng.random(n)/KMS; v=np.sqrt(so**2+2*GM/r); d=rng.normal(size=(n,3)); d/=np.linalg.norm(d,axis=1)[:,None]; V=d*v[:,None]
        h=np.cross(x,V); hn=np.linalg.norm(h,axis=1); e_=np.cross(V,h)/GM-x/r[:,None]; e=np.linalg.norm(e_,axis=1); eh=e_/e[:,None]; qh=np.cross(h/hn[:,None],eh); inn=eh/e[:,None]+qh*np.sqrt(np.maximum(1-1/e**2,0))[:,None]
        w=dens(inn*(so*KMS)[:,None])*(v*KMS)*(so*KMS)*150*4*np.pi*4/3*np.pi*Rm**3/(N*n)*365.25; jd=2460676.5+365.25*rng.random(n); S=R.sky(x[:,0],x[:,1],x[:,2],V[:,0],V[:,1],V[:,2],H,jd); ok,c1,ce,cd=R.cell(*S[:4]); np.add.at(tot,(c1[ok],ce[ok],cd[ok]),w[ok]); sq.append(w[ok].sum())
    q=np.load(B+'/third_program/data/i_%g.npz'%H); C=q['C'].astype(int); L=np.bincount(C,minlength=R.nv*R.no*ne*nd).reshape(tot.shape)*float(q['w'])*float(q['st']); k=z['a'][:,None,None]*z['g'][None,:,None]*z['d'][None,None,:]
    a=lambda T:T.reshape(R.nv,R.no,ne,nd); print('H %.1f days in sight a year for 1 per cubic au: mine %.4g (+- %.1f%%), theirs %.4g, ratio %.3f | days weighted with the finding chance: %.3f'%(H,tot.sum(),100*np.std(sq)*N/np.sqrt(N)/tot.sum(),L.sum(),L.sum()/tot.sum(),(L*k).sum()/(tot*k).sum())); print('    theirs/mine by V',[(float(R.VB[i]),round(float(a(L)[i].sum()/max(a(tot)[i].sum(),1e-9)),2)) for i in range(R.nv) if a(L)[i].sum()>.005*L.sum()],'by speed',np.round(a(L).sum((0,2,3))/np.maximum(a(tot).sum((0,2,3)),1e-9),2),'by elongation',np.round(a(L).sum((0,1,3))/a(tot).sum((0,1,3)),2),'by declination',np.round(a(L).sum((0,1,2))/a(tot).sum((0,1,2)),2),flush=True)
print('RESULT iso done')
