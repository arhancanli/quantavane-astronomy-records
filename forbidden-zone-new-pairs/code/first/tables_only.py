# paths: P = folder of this package, D = its tables, W = folder with the fetched files (environment variable FZ_WORK, else work/ inside the package)
import os as _o,sys as _s; _h=_o.path.dirname(_o.path.abspath(__file__)); _s.path.insert(0,_h); P=_o.path.dirname(_o.path.dirname(_h))+'/'; D_=P+'data/'; W_=_o.environ.get('FZ_WORK',P+'work').rstrip('/')+'/'; S_=W_+'summary/'; _o.makedirs(S_,exist_ok=True)
# lane forbidden, program 2: own code, table numbers only, grid sums. python prog2.py old|new
import json,sys,h5py,numpy as np
def rel(n):
    p=h5py.File(W_+f'fits/transition_spin_powerlaw1peak2_{n}_result.hdf5','r')['posterior']; return lambda k:np.asarray(p[k],float)
g,n=rel('m2gap_fixed_identical'),rel('nogap')
# coarse tables of the released fits: cells with their weights
def cells(cols,bins):
    H,E=np.histogramdd(np.stack(cols,1),bins=bins); c=[(e[1:]+e[:-1])/2 for e in E]; I=np.argwhere(H>0); return np.array([[c[j][i[j]] for j in range(len(c))] for i in I]),H[tuple(I.T)]/H.sum()
Gc,Gw=cells([g('beta'),g('gap_low'),g('gap_low')+g('gap_width')],[8,30,12]); bn=n('beta'); Nc,Nw=cells([bn],[24]); mu,sg=float(np.mean(g('mu_chi_eff_low'))),10**float(np.mean(g('log_sigma_chi_eff_low')))
x=np.exp(np.linspace(np.log(12),np.log(280),300)); y=np.exp(np.linspace(np.log(4),np.log(280),330)); X,Y=np.meshgrid(x,y,indexing='ij'); OK=Y<=X; dx,dy=np.gradient(x),np.gradient(y); V=((X*Y)**.6/(X+Y)**.2)**2.5*OK
pm=np.zeros_like(x)
for a,l0,l1,m,s in zip(*[n(k)[::60] for k in('alpha','lam_0','lam_1','mpp_2','sigpp_2')]): pm+=l0*(a-1)*6**(a-1)*x**-a+(1-l0-l1)*np.exp(-(x-m)**2/2/s/s)/s/2.5066
h=pm*(Y**np.median(bn)*V*dy).sum(1)/x**(np.median(bn)+1)
def cond(b,lo=None,hi=None,fall=None):   # density of m2 given m1 among DETECTED events, divided by the sensitivity
    f=Y**b*OK
    if lo is not None: f=f*((Y<lo)|(Y>hi))
    if fall is not None: f=f*fall
    return f/np.maximum((f*V*dy).sum(1,keepdims=True),1e-300)
def ev(names,far=1.):
    d={}
    for e in json.load(open(D_+'events.json')):
        if e['catalog'] in names and (e['name'] not in d or e['version']>d[e['name']]['version']): d[e['name']]=e
    out=[]
    for k in sorted(d):
        p={q['name']:q for q in d[k]['default_parameters']}
        if 'mass_1_source' in p and 'far' in p and p['far']['best']<=far and p['mass_2_source']['best']>3 and p['mass_1_source']['best']>=28: out.append((k,p))
    return out
def half(v,p):  # split normal in the value itself
    s=np.where(v<p['best'],abs(p['lower_error']),abs(p['upper_error']))/1.645; return np.exp(-.5*((v-p['best'])/s)**2)
def like(p):
    s1,s2,sM=[(abs(p[k]['lower_error'])+abs(p[k]['upper_error']))/3.29 for k in('mass_1_source','mass_2_source','total_mass_source')]; r=np.clip((sM**2-s1**2-s2**2)/2/s1/s2,-.95,.95); a=np.log(X/p['mass_1_source']['best'])/(s1/p['mass_1_source']['best']); b=np.log(Y/p['mass_2_source']['best'])/(s2/p['mass_2_source']['best']); return np.exp(-.5*(a*a-2*r*a*b+b*b)/(1-r*r))*OK*dx[:,None]*dy[None,:]
rng=np.random.default_rng(8); s_a=rng.uniform(0,.99,(2,300000))*rng.uniform(-1,1,(2,300000)); ce=np.linspace(-1,1,101); cc=(ce[1:]+ce[:-1])/2
def run(E,zeta):
    D=[(k,p) for k,p in E if p['mass_1_source']['best']>=44]; ph=h[:,None]; g0=cond(np.median(bn)); lg=np.zeros(len(Gc)); ln=np.zeros(len(Nc)); n50=0; K=0; row=[]
    CG=[cond(*c) for c in Gc[Gw>2e-3]]; w=Gw[Gw>2e-3]; CN=[cond(c[0]) for c in Nc]; lg=lg[Gw>2e-3]; zone=(Y>44)&(Y<113)
    for k,p in D:
        L=like(p)*ph; a=np.array([(L*c).sum() for c in CG]); b=np.array([(L*c).sum() for c in CN]); a+=.5/400*b.mean(); q=L*g0; f=q[zone].sum()/q.sum(); n50+=f>.5; K+=f; lg+=np.log(a); ln+=np.log(b); row.append((k,round(float(f),2),round(float(np.log((a*w).sum()/w.sum()/(b*Nw).sum())),2)))
    m=lambda l,w:l.max()+np.log((np.exp(l-l.max())*w).sum()/w.sum()); A=m(lg,w)-m(ln,Nw); S=0; S1=0
    ed,ew=np.histogram(g('gap_low'),40); ec=(ew[1:]+ew[:-1])/2; bell=np.exp(-(cc-mu)**2/2/sg**2)/sg/2.5066+1e-3; flat=(abs(cc)<.47)/.94+1e-3; tot=np.zeros(40); bl=np.zeros(len(zeta)); ob=0
    for k,p in E:
        if p.get('chi_eff',{}).get('best') is None: continue
        q=min(1,p['mass_2_source']['best']/p['mass_1_source']['best']); pr=np.histogram((s_a[0]+q*s_a[1])/(1+q),ce,density=True)[0]+1e-2; l=half(cc,p['chi_eff'])/pr; l/=l.sum(); u,v=(l*flat).sum(),(l*bell).sum(); m1=half(x,p['mass_1_source'])*h*dx; m1/=m1.sum(); up=np.array([m1[x>e].sum() for e in ec]); tot+=np.log(up*u+(1-up)*v); bl+=np.log(zeta*u+(1-zeta)*v); ob+=np.log(v)
    Bb=m(tot,ed/ed.sum())-m(bl,np.ones(len(zeta))); return dict(nD=len(D),nS=len(E),A2=round(float(A),2),n50=int(n50),K=round(float(K),1),B2=round(float(Bb),2),B2_onebell=round(float(m(tot,ed/ed.sum())-ob),2)),row,D
def fallfit(E):  # smooth fall 1/(1+(m2/m0)^s) fitted to old events by grid; returns best shapes with weights
    P=[(m0,s,b) for m0 in np.arange(25,75,5.) for s in (4,8,12,16,24) for b in (.5,1.5,2.5)]; l=np.zeros(len(P)); C=[cond(b,fall=1/(1+(Y/m0)**s)) for m0,s,b in P]
    for k,p in E:
        L=like(p)*h[:,None]; l+=np.log([(L*c).sum() for c in C])
    return P,C,l
if __name__=='__main__':
    k0,n0=json.load(open(D_+'zeta_old.json')); z=np.random.default_rng(9).beta(k0+1,n0-k0+1,400); old=ev(('GWTC-2.1-confident','GWTC-3-confident','GWTC-4.0')); E=old if sys.argv[1]=='old' else ev(('GWTC-5.0','GWTC-6.0'))
    r,row,D=run(E,z); print('RESULT2',sys.argv[1],r)
    P,C,l=fallfit([e for e in old if e[1]['mass_1_source']['best']>=44]); i=np.argsort(-l)[:3]; print('steep fall, best on old:',[P[j] for j in i],'dlnL',np.round(l[i]-l[i[0]],1))
    if sys.argv[1]=='new':
        l2=np.zeros(len(P)); lnn=np.zeros(len(Nc)); CN=[cond(c[0]) for c in Nc]
        for k,p in D: L=like(p)*h[:,None]; l2+=np.log([(L*c).sum() for c in C]); lnn+=np.log([(L*c).sum() for c in CN])
        f=lambda a:a.max()+np.log(np.exp(a-a.max()).sum()); fall=f(l+l2)-f(l); ng=lnn.max()+np.log((np.exp(lnn-lnn.max())*Nw).sum()); print('ln odds steep fall against no gap on new: %.2f; so gap against steep fall %.2f'%(fall-ng,r['A2']-(fall-ng)))
    print(sorted(row,key=lambda t:-t[1])[:10])
