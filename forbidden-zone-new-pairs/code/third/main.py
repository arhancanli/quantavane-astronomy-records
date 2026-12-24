# third program, written for the last check without the readers of the other two: (1) ln odds of the zone from ALL rows of the 42 heavy pairs, (2) the edge. usage: python main.py (needs the fetched files; about 20 seconds)
import h5py,json,os,time,numpy as np
from math import erf
P=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))+'/'; W=os.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; t0=time.time(); rng=np.random.default_rng(424242)
# grids in ln mass
da=.06; A=np.arange(np.log(30.),np.log(300.),da); a_=A+da/2; db=.0125; Bg=np.arange(np.log(3.),np.log(300.),db); b_=Bg+db/2; m1,m2=np.exp(a_),np.exp(b_); nA,nB=len(a_),len(b_)
def turn(m,lo,d):
    x=m-lo; o=np.where(x<=0,0.,1.); k=(x>0)&(x<d); o[k]=1/(1+np.exp(np.clip(d/x[k]+d/(x[k]-d),-500,500))); return o
cdf=lambda x:np.array([.5*(1+erf(v/2**.5)) for v in np.atleast_1d(x)])
def post(f): p=h5py.File(W+'fits/'+f+'_result.hdf5','r')['posterior']; return {k:np.asarray(p[k][:],float) for k in p}
def zone_law(d,k,lo,hi): return m2**d['beta'][k]*turn(m2,d['mlow_2'][k],d['delta_m_2'][k])*((m2<lo)|(m2>hi))
def pair_law(d,k):   # m2 factor only: broken power law + two bells, cut at mmin and mmax, times m2^beta (pairing)
    g=lambda n:d[n+'_m2'][k]; lo,hi,mb,a1,a2=g('mmin'),g('mmax'),g('mb'),g('alpha1'),g('alpha2'); s=(m2>=lo)&(m2<=hi); I=lambda a,l,h:mb**a*((h**(1-a)-l**(1-a))/(1-a) if abs(1-a)>1e-6 else np.log(h/l))
    bp=np.where(m2<mb,(m2/mb)**-a1,(m2/mb)**-a2)*s/(I(a1,lo,min(mb,hi))+(I(a2,mb,hi) if hi>mb else 0)); o=g('lam')*0 if False else d['lam_m2_0'][k]*bp
    for l,mu,sg in((d['lam_m2_1'][k],g('mu1'),g('sigma1')),(1-d['lam_m2_0'][k]-d['lam_m2_1'][k],g('mu2'),g('sigma2'))): o=o+l*np.exp(-.5*((m2-mu)/sg)**2)/sg/2.5066283/max(1-cdf((lo-mu)/sg)[0],1e-12)*(m2>=lo)
    return o*turn(m2,lo,g('delta'))*(m2<=hi)*m2**d['beta'][k]
Z=post('powerlaw1peak2_m2gap'); S=post('powerlaw2peak2_q_no231123'); N=post('powerlaw1peak2_nogap'); nz,ns=len(Z['beta']),len(S['beta'])
F={'zone':np.stack([zone_law(Z,k,Z['gap_low'][k],Z['gap_low'][k]+Z['gap_width'][k]) for k in range(nz)]).astype(np.float32),'smooth':np.stack([pair_law(S,k) for k in range(ns)]).astype(np.float32)}
kn=rng.permutation(len(N['beta']))[:300]; F['none']=np.stack([zone_law(N,k,1e9,1e9) for k in kn]).astype(np.float32)
for n in F: F[n]/=F[n].max(1)[:,None]
print('laws',{n:v.shape for n,v in F.items()},'%.0f s'%(time.time()-t0),flush=True)
# sensitivity: found official injections of O4b,c, density per dm1 dm2 (own cosmology integral)
z=np.linspace(0,4,2001); E=np.sqrt(.3065*(1+z)**3+.6935); D=np.concatenate([[0],np.cumsum((1/E[1:]+1/E[:-1])/2*(z[1]-z[0]))]); a=np.load(W+'inj.npz'); X=a['x']; c={k:X[:,i] for i,k in enumerate(a['cols'])}
far=np.min(np.stack([np.where(c[k]>=0,c[k],np.inf) for k in c if k.endswith('far')]),0); k=(far<=1)&(c['time_geocenter']>=1396417050)&(c['mass2_source']>3); x1,x2,zz=c['mass1_source'][k],c['mass2_source'][k],c['z'][k]
iw=c['weights'][k]*np.interp(zz,z,D**2/E)*(1+zz)**2.1*np.exp(-(c['lnpdraw_mass1_source']+c['lnpdraw_mass2_source_GIVEN_mass1_source']+c['lnpdraw_z'])[k])
ea=np.append(A,A[-1]+da); eb=np.append(Bg,Bg[-1]+db); H,_,_=np.histogram2d(np.log(x1),np.log(x2),[ea,eb],weights=iw)   # = V dm1 dm2 summed per cell
Vd=H/(m1*da)[:,None]                                             # integral over the cell in m2 of V dm2
# smooth V: ln V = c0+c1 lnMc+c2 lnMc^2+c3 q on coarse cells with m1>30
ca=np.arange(np.log(30),np.log(300),.16); cb=np.arange(np.log(6),np.log(300),.16); h0,_,_=np.histogram2d(np.log(x1),np.log(x2),[ca,cb],weights=iw); hc,_,_=np.histogram2d(np.log(x1),np.log(x2),[ca,cb]); cx,cy=np.meshgrid(ca[1:]-.08,cb[1:]-.08,indexing='ij'); g=(hc>=15)&(cy<cx-.16)
mc=lambda u,v:.6*(u+v)-.2*np.log(np.exp(u)+np.exp(v)); fe=lambda u,v:np.stack([np.ones_like(u),mc(u,v),mc(u,v)**2,np.exp(v-u)],-1); y=np.log(h0[g])-cx[g]-cy[g]; sq=np.sqrt(hc[g]); co=np.linalg.lstsq(fe(cx[g],cy[g])*sq[:,None],y*sq,rcond=None)[0]; print('injections used',k.sum(),'with m1>30:',(x1>30).sum(),'fit residual rms',((y-fe(cx[g],cy[g])@co)*sq).std().round(2),'slope of lnV with lnMc at 30:',round(co[1]+2*co[2]*np.log(30),2))
gA,gB=np.meshgrid(a_,b_,indexing='ij'); low=(gB<=gA)
def Vs(p=None): v=np.exp(fe(gA,gB)@co) if p is None else np.exp(p*mc(gA,gB)); return v*low/v[low].max()*m2[None,:]*db
VV={'fit':Vs(),'5/3':Vs(5/3),'2.5':Vs(2.5)}
f1=lambda k:(N['lam_0'][k]*(m1**-N['alpha'][k])*(N['alpha'][k]-1)/(N['mlow_1'][k]**(1-N['alpha'][k])-300**(1-N['alpha'][k]))+sum(l*np.exp(-.5*((m1-u)/s)**2)/s/2.5066 for l,u,s in((N['lam_1'][k],N['mpp_1'][k],N['sigpp_1'][k]),(1-N['lam_0'][k]-N['lam_1'][k],N['mpp_2'][k],N['sigpp_2'][k]))))
def hh(V): return np.mean([f1(k)/((F['none'][i][None,:]*low*m2*db).sum(1))*(V@F['none'][i]) for i,k in enumerate(kn)],0)
# the 42 heavy pairs, every row
ev={}
for e in json.load(open(P+'data/events.json')):
    if e['catalog'] in('GWTC-5.0','GWTC-6.0') and (e['name'] not in ev or e['version']>ev[e['name']]['version']): ev[e['name']]=e
par=lambda e:{q['name']:q['best'] for q in e['default_parameters']}; L=[n for n,e in sorted(ev.items()) if par(e).get('far') is not None and par(e)['far']<=1 and (par(e).get('mass_2_source') or 0)>3 and (par(e).get('mass_1_source') or 0)>=44]
HE=np.zeros((len(L),nA,nB),np.float32); CV=[]; rows=0
for i,n in enumerate(L):
    q=np.load(W+f'pe/{n}.npz'); u,v=np.maximum(q['m1'],q['m2']).astype(float),np.minimum(q['m1'],q['m2']).astype(float); w=(1+q['z'].astype(float))**1.1; rows+=len(u); assert len(u)==int(q['n']); HE[i]=np.histogram2d(np.log(u),np.log(v),[ea,eb],weights=w/len(u))[0]; l=np.log(np.stack([u,v])); ww=w*u*v; ww/=ww.sum(); mu=l@ww; CV.append(((l-mu[:,None])*ww)@(l-mu[:,None]).T)
print('heavy pairs',len(L),'rows',rows,'%.0f s'%(time.time()-t0),flush=True); CV=np.array(CV)
lme=lambda x:float(x.max()+np.log(np.exp(x-x.max()).mean())); ess=lambda x:float(np.exp(x-x.max()).sum()**2/np.exp(2*(x-x.max())).sum())
def real(FF,V):   # ln Z per draw and pair
    h=hh(V); T=V@FF.T; o=np.empty((len(FF),len(L))); r=(h[:,None]/np.maximum(T,1e-300))
    for i in range(len(L)): o[:,i]=np.log(np.maximum(((HE[i]@FF.T)*r).sum(0),1e-300))
    return o
OUT={}; start={}
for vn,V in VV.items():
    l={n:real(F[n],V) for n in F}; s={n:x.sum(1) for n,x in l.items()}; start[vn]=s; mm=S['mmax_m2']; w=np.exp(s['smooth']-s['smooth'].max()); w/=w.sum()
    print('SENS',vn,'zone-none %+.2f  zone-smooth %+.2f  ess zone %.0f of %d, smooth %.0f of %d | weight of smooth draws with hard end below 50: %.2f, 50-57: %.2f, above 57: %.2f, above 75: %.2f | zone against smooth with end <50 %+.2f, >57 %+.2f, >75 %+.2f, >100 %+.2f'%(lme(s['zone'])-lme(s['none']),lme(s['zone'])-lme(s['smooth']),ess(s['zone']),nz,ess(s['smooth']),ns,w[mm<50].sum(),w[(mm>=50)&(mm<57)].sum(),w[mm>=57].sum(),w[mm>=75].sum(),*[lme(s['zone'])-lme(s['smooth'][q]) for q in(mm<50,mm>=57,mm>=75,mm>=100)]),flush=True)
    if vn=='fit':
        sub=[lme(s['zone'][i::4])-lme(s['smooth'][i::4]) for i in range(4)]; print('  four separate quarters of the draws:',np.round(sub,2)); lo=[lme(s['zone']-l['zone'][:,i])-lme(s['smooth']-l['smooth'][:,i]) for i in range(len(L))]; print('  leave one out zone-smooth %.2f to %.2f'%(min(lo),max(lo)))
    # edge
    e=np.arange(30.,96.); X=np.zeros((len(e),60)); 
    for hi,lab in((113.,'far side 113'),(1e9,'no far side')):
        for i,x in enumerate(e): X[i]=real(np.stack([zone_law(N,q,x,hi) for q in kn[:60]]),V).sum(1)
        p=np.exp(X-X.max()).mean(1); p/=p.sum(); qe=np.interp([.05,.5,.95],np.cumsum(p)-p/2,e); print('  edge, %s: %.1f (%.1f to %.1f), peak %.0f'%(lab,qe[1],qe[0],qe[2],e[p.argmax()]),flush=True)
print('RESULT main done %.0f s'%(time.time()-t0))
