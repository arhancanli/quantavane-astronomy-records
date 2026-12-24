import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, json, time, pickle, ry3_fit as F
from scipy import stats
from scipy.optimize import minimize_scalar
Z=np.load(F.R0+'data/tmpl_e_250_0.1.npz',allow_pickle=True); NM=[tuple(q) for q in Z['name']]; TT={n:t for n,t in zip(NM,Z['t'])}; WL=Z['wl']
CH,CHc,CO,COs,H2=('CH4',.06,1.5),('CH4',.06,.01),('CO2',.01,1.),('CO2',4e-4,1.),('H2O',1e-3,1.)
def re_mean(a,C):
    """random effects on values a with covariance C; Hartung-Knapp error, t distribution; returns mean, err, tau, seen sigma, excluded sigma (A=1)"""
    n=len(a); o=np.ones(n)
    def nll(lt): K=C+np.exp(2*lt)*np.eye(n); Ki=np.linalg.inv(K); q=o@Ki@o; m=o@Ki@a/q; return .5*(np.linalg.slogdet(K)[1]+(a-m)@Ki@(a-m)+np.log(q))
    g=np.linspace(-6,2,81); f=[nll(x) for x in g]; lt=g[int(np.argmin(f))]; tau=0. if lt<-5.9 else float(np.exp(lt)); K=C+tau**2*np.eye(n); Ki=np.linalg.inv(K); q=o@Ki@o; m=o@Ki@a/q; hk=max(1.,((a-m)@Ki@(a-m)/(n-1)))**.5; s=hk/q**.5
    z=lambda x: float(np.sign(x)*-stats.norm.ppf(min(max(stats.t.sf(abs(x),n-1),1e-300),.5))); return float(m),float(s),tau,z(m/s),z((1-m)/s),float((a-o@np.linalg.solve(C,a)/(o@np.linalg.solve(C,o)))@np.linalg.solve(C,(a-o@np.linalg.solve(C,a)/(o@np.linalg.solve(C,o)))))
def combos(lab,x,C,V):
    De=np.mean([D for d in V for p,D in zip(d['pl'],d['D']) if p==4]); Db=np.mean([D for d in V for p,D in zip(d['pl'],d['D']) if p==1]); r=De/Db; E=[i for i,l in enumerate(lab) if l[1]==4]; B=[i for i,l in enumerate(lab) if l[1]==1]; new=[i for i in E if not lab[i][0].startswith('01331')]; old=[i for i in E if lab[i][0].startswith('01331')]; P=[(i,j) for i in E for j in B if lab[i][0]==lab[j][0]]; n=len(lab); res={}
    def lin(M): M=np.array(M); return M@x,M@C@M.T
    u=lambda i: np.eye(n)[i]; mb=np.zeros(n); wb=np.array([1/(C[j,j]+.3**2) for j in B]); mb[B]=wb/wb.sum()
    for k,I in (('e all',E),('e old',old),('e new',new)):
        res[k]=re_mean(*lin([u(i) for i in I])); a,c=lin([u(i)-r*mb for i in I]); res[k+' - mean b']=re_mean(a,c)
    res['pairs']=re_mean(*lin([u(i)-r*u(j) for i,j in P])); res['b in e units']=re_mean(*lin([r*u(j) for j in B])); return res,r
def series(V,w): return [d['y']@w for d in V]
if __name__=='__main__':
    t0=time.time(); V,ld=F.prepare(); print('white limb darkening c %.3f a %.3f'%(ld['c'],ld['a']))
    for d in V: w=d['w']; print(d['v'],'pl',d['pl'],'dt s',[round((a-b)*86400) for a,b in zip(d['T0'],d['TF'])],'depth',[round(x*1e6) for x in d['D']],'+-',[round(x) for x in w['eD']],'red %d ppm %d min white %d'%(w['par'][0],w['par'][1]*1440,w['par'][2]),'flare cut %.2f'%d['bad'].mean(),'in e %.2f'%(d['bad'][F.sh(d['t'],4,d['T0'][d['pl'].index(4)],ld['c'],ld['a'])>.5].mean()),'spot bins',int(d['spot'].sum()),flush=True)
    sig=np.median([1.4826*np.median(abs(np.diff(d['y'][d['okb']],axis=0)),0)/2**.5 for d in V],0)*np.sqrt(1/28+1/60); print('photon error of one transit per channel, ppm',np.round(sig[::4]))
    pickle.dump((V,ld,sig),open(F.C2+'prep.pkl','wb')); out={}
    for n in (CH,CHc,('CH4',1e-3,1.),CO,COs):
        T=TT[n]; oth=[TT[q] for q in (CH,CO,H2) if q[0]!=n[0]]
        for opt in ('main','v1','v2','v3','v4','v5','v6','v7'):
            w=F.weights(T,WL,sig) if opt not in('v3','v4','v5') else F.weights(T,WL,sig,deg=1) if opt=='v3' else F.weights(T,WL,sig,oth) if opt=='v4' else F.bandw(T,WL,n[0]); lab,x,C,par,zs,g=F.depths(V,series(V,w),opt,opt=='main'); res,r=combos(lab,x,C,V); out['%s|%g|%g|%s'%(*n,opt)]=dict(lab=lab,x=x.tolist(),C=C.tolist(),res=res,w=w.tolist())
            if opt=='main': z=np.array([q[1] for q in zs]); print('-- %s %g %g bar  fake transits %d, width of z %.2f, robust %.2f; noise red/white median %.2f; LD terms %s'%(*n,len(z),z.std(),1.4826*np.median(abs(z-np.median(z))),np.median([p[1] for p in par]),np.round(np.r_[g[0]/g[1]],1)))
            print('   %-5s'%opt,' | '.join('%s %+.2f+-%.2f (x%.1f)'%(k.replace(' - mean b','-mb').replace('b in e units','b'),v[0],v[1],v[4]) for k,v in res.items()),flush=True)
    json.dump(out,open(F.C2+'third.json','w'))
    for n in (CH,CO):   # invented air in the raw channels
        Vi,_=F.prepare(inj=TT[n],ldin=ld); w=F.weights(TT[n],WL,sig); lab,x1,C,*_=F.depths(Vi,series(Vi,w)); lab,x0,C,*_=F.depths(V,series(V,w)); e=[i for i,l in enumerate(lab) if l[1]==4]; print('injection',n,'comes back at %.3f, scatter %.3f'%((x1-x0)[e].mean(),(x1-x0)[e].std()))
    print('RESULT third program, series',len(out),'seconds',round(time.time()-t0))
