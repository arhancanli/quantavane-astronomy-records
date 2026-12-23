exec(open('code/core.py').read()); import time; t0=time.time(); rng=np.random.default_rng(20261223)
def chance(names,before,nmc=200000,flat=False):
    obs=[];sim=np.zeros((nmc,4))
    for n in names:
        o=BY[n]; v,O=real(o); e=o['el'][1]; obs.append(xypq(e,o['el'][2],v[0],O[0])); c=cloud(o,finds(before=before,excl=n),rng,n=20000,fixi=False,flat=flat); j=rng.integers(0,20000,nmc); sim+=xypq(e,c[2][j],c[0][j,0],c[1][j,0]).T/len(names)
    ob=np.mean(obs,0); mu=sim.mean(0); out={}
    for lab,ix in (('all',[0,1,2,3]),('varpi',[0,1]),('pole',[2,3])):
        S=np.linalg.inv(np.cov(sim[:,ix].T)); d=lambda z: np.einsum('...i,ij,...j',z,S,z); out[lab]=float((d(sim[:,ix]-mu[ix])>=d(ob[ix]-mu[ix])).mean())
    ang=lambda z: np.degrees(np.arctan2(z[1],z[0]))%360; return ob,mu,out,ang(ob),ang(mu)
J21=Time('2021-08-20').jd; J18=Time('2018-07-01').jd; res={}
for lab,nm,bf in (('BB21 11 objects',OLD,J21),('BB19 14 objects',B19,J18)):
    for flat in (False,True):
        ob,mu,p,a,b=chance(nm,bf,flat=flat); print(lab,'flat' if flat else 'r2  ','mean',np.round(ob,3),'dir %.0f'%a,'bias mean',np.round(mu,3),'dir %.0f'%b,'chance',{k:round(v,4) for k,v in p.items()}); res[lab+str(flat)]=p
# K3 two-dimensional conditional method
def cond2(names,when=None):
    vs=[];nu=[]
    for n in names:
        o=BY[n]; q=o if when is None else at(o['el'],when); vs.append(o['el'][3]+o['el'][4]); nu.append(q['f'])
    vs=np.array(vs);nu=np.array(nu); m=np.radians(np.arange(0,360,1.))[:,None,None]; k=np.arange(0,12,.05)[None,:,None]
    a=k*np.cos(vs-m); b=k*np.cos(vs+2*nu-m); L=(a-np.logaddexp(a,b)).sum(2)+len(vs)*np.log(2); i=np.unravel_index(L.argmax(),L.shape); return np.sqrt(2*L.max()),i[0],i[1]*.05
print('K3 at discovery: Z=%.2f dir=%d k=%.2f'%cond2(OLD),'| at 2026: Z=%.2f dir=%d k=%.2f'%cond2(OLD,Time('2026-04-01').jd)); print('sec %.0f'%(time.time()-t0))
