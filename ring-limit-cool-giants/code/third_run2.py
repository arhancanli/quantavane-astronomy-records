"""Third program: physics of the rings, selection, threshold statistics, second mode"""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from third_size import *; from scipy.stats import binom
S=A.S; y,se=yz(S); X=dm(S); q=dirs(); D=gain(q,SAT); C=A.C; yc,sc=yz(C); Xc=dm(C); N=len(S); nc=len(C)
YY,XX,SS=np.r_[y,yc],np.r_[X,Xc],np.r_[se,sc]
def full(Dc,elig=None,lz=0.): 
    """cool planets + control planets (never ringed)"""
    Dc=np.broadcast_to(np.atleast_2d(Dc),(N,np.shape(Dc)[-1])); el=np.ones(N,bool) if elig is None else elig; return post(YY,XX,SS,np.r_[Dc,np.zeros((nc,Dc.shape[1]))],elig=np.r_[el,np.zeros(nc,bool)],lzr=lz,n=3000)
# second mode of the free relation: independent check by brute optimisation of the likelihood
def nll(p,f,yy,XX_,s0,D_): s=np.sqrt(np.exp(2*p[-1])+s0**2); r=yy-XX_@p[:-1]; a=np.exp(-.5*(r/s)**2)/s; b=(np.exp(-.5*((r[:,None]-D_)/s[:,None])**2)).mean(1)/s; return -np.log((1-f)*a+f*b+1e-300).sum()+(0 if math.log(.01)<p[-1]<math.log(.4) else 1e6)
c0=np.linalg.lstsq(X,y,rcond=None)[0]; pr={}
for f in (0,.05,.3,.6,.8,.9,.97,1.): pr[f]=min(minimize(nll,np.r_[c0-np.eye(4)[0]*d,l],args=(f,y,X,se,D),method='Nelder-Mead',options=dict(maxiter=9000,maxfev=9000,xatol=1e-5,fatol=1e-5)).fun for d in (0,.2,.35) for l in (-4,-2.4))
print('profile -lnL minus f=0:',{k:round(v-pr[0],2) for k,v in pr.items()},flush=True)
base=full(D); out('A Saturn copy, cool + control planets',base)
# physics
M=np.array([p['M'] for p in S]); a=np.array([p['a'] for p in S]); Ms=np.array([p['Ms'] for p in S]); F=np.array([p['F'] for p in S]); e=np.nan_to_num([p['e'] for p in S]); age=np.array([p['age'] if p['age']==p['age'] else 3. for p in S]); P=np.array([p['P'] for p in S])
cf=np.linalg.lstsq(XX,YY,rcond=None)[0]; Rm=np.exp(X@cf); rho=1.326*.9354*M/Rm**3; T=278.*F**.25
print('temperature of a black ring particle: min %.0f median %.0f max %.0f K; below 170 K (ice): %d of 60; planet density median %.2f'%(T.min(),np.median(T),T.max(),(T<170).sum(),np.median(rho)))
roche={r:2.456*(rho/r)**(1/3) for r in (.9,1.5,2.5,3.5,5.)}
for r,v in roche.items(): print('  Roche edge for ring matter %.1f g/cm3: median %.2f; at least 2.27: %d, 2.0: %d, 1.6: %d, 1.3: %d of 60'%(r,np.median(v),(v>=2.27).sum(),(v>=2.0).sum(),(v>=1.6).sum(),(v>=1.3).sum()))
G=6.674e-11; MJ=1.898e27; RJ=7.1492e7; Mo=1.989e30; au=1.496e11; yr=3.156e7; mp,rp,ms,aa=M*MJ,Rm*RJ,Ms*Mo,a*au*np.sqrt(1-e**2)
tau1=.26*mp*rp**2*1.76e-4/(1.5*G*ms**2*rp**5/aa**6)/yr/1e9    # Gyr for Q/k2=1, Jupiter's spin
keep={Q:(tau1*Q>age) for Q in (1e4,1e5,1e6)}
for Q in keep: print('  tides slower than the age (missing: 3 Gyr) for Q/k2=%.0e: %d of 60; median time at P<30 d %.2g Gyr, P>50 d %.2g Gyr'%(Q,keep[Q].sum(),np.median(tau1[P<30]*Q),np.median(tau1[P>50]*Q)))
nn=2*np.pi/(P*86400); 
for t,J in (("Saturn's J2 0.0163",np.full(N,.0163)),('spin locked to the orbit',.5/3*2.5*nn**2*rp**3/(G*mp))): RL=(2*J*rp**2*aa**3*np.sqrt(1-e**2)**0*(mp/ms))**.2/rp; print('  Laplace radius,',t,': median %.2f planet radii; above 2.27: %d of 60'%(np.median(RL),(RL>2.27).sum()))
full_=[(r,Q,(roche[r]>=2.27)&keep[Q]) for r in (2.5,3.5) for Q in (1e5,1e6)]; print('  share of the 60 where the full Saturn size fits AND the tilt survives:',[(r,'%.0e'%Q,int(k.sum())) for r,Q,k in full_])
def cutring(edge,op=None):
    o=[]
    for x in edge: 
        z=tuple((u,min(v,x),t) for u,v,t in SAT if x>u); o.append(gain(q,z) if op is None and z else (gain(q,op=op,ri=1.24,ro=x) if op is not None and x>1.26 else np.zeros(len(q))))
    return np.array(o)
for r in (2.5,3.5): 
    ed=np.minimum(roche[r],2.27); out('B Saturn zones cut at the Roche edge, matter %.1f, all 60'%r,full(cutring(ed)))
    for Q in (1e5,1e6): out('B   same, only planets that keep a tilt, Q/k2 %.0e (n=%d)'%(Q,keep[Q].sum()),full(cutring(ed),elig=keep[Q]))
    out('B opaque ring to the Roche edge, matter %.1f, tilt kept 1e5'%r,full(cutring(np.minimum(roche[r],9),1.),elig=keep[1e5]))
for r,Q,k in full_: out('B full Saturn copy only where possible: matter %.1f, Q/k2 %.0e (n=%d)'%(r,Q,k.sum()),full(D,elig=k))
# selection
print('C loss of a share of all ringed planets: limit on the true share'); 
for u in (base['u95'],): print('   ',{L:round(u/(1-L+L*u),3) for L in (0,.25,.5,.75,.9)})
s=np.sqrt(np.std(YY-XX@cf)**2+se**2)
from scipy.special import erfc
for cutR in (1.3,1.4,1.5):
    for L in (.25,.5,.75,1.):
        z0=1-L*.5*erfc((math.log(cutR)-np.log(Rm))/s/2**.5); z1=(1-L*.5*erfc((math.log(cutR)-np.log(Rm)[:,None]-D[None,:])/s[:,None]/2**.5)).mean(1); lz=float(np.log(z1/z0).mean()); r=full(D,lz=lz); print('   loses %3.0f%% of all with apparent radius over %.1f RJ: ringed kept %.2f -> 95%% limit %.3f'%(100*L,cutR,math.exp(lz),r['u95']),flush=True)
# threshold statistics, leave one out relation
from numpy.linalg import lstsq
z=[];pd_=[]
for i in range(N): k=np.arange(len(YY))!=i; c=lstsq(XX[k],YY[k],rcond=None)[0]; sd=np.std(YY[k]-XX[k]@c); sc_=max(1.4826*np.median(abs(YY[k]-XX[k]@c)),.0); st=math.hypot(sd,se[i]); r=y[i]-X[i]@c; z.append(r/st); pd_.append([(.5*erfc((t*st-D)/st/2**.5)).mean() for t in (2.,2.5,3.)])
z=np.array(z); pd_=np.array(pd_)
for j,t in enumerate((2.,2.5,3.)):
    n=(z>t).sum(); ne=pd_[:,j].sum(); g=ff; fp=.5*erfc(t/2**.5)
    def cdf(f): # Poisson binomial, probability of <= n above threshold without counting false alarms (conservative)
        pmf=np.array([1.]); 
        for p in f*pd_[:,j]: pmf=np.convolve(pmf,[1-p,p])
        return pmf[:n+1].sum()
    u=next(f for f in g if cdf(f)<=.05); print('D threshold %.1f sigma: found %d %s, expected false %.1f, effective planets %.1f of 60, classical 95%% limit %.3f, 3/Neff %.3f'%(t,n,[S[i]['name'] for i in np.where(z>t)[0]],60*fp,ne,u,3/ne))
print('largest z',[(S[i]['name'],round(z[i],2)) for i in np.argsort(-z)[:4]])
# undecided big objects in the public TESS list
import csv
R=[(float(r['pl_rade'] or 'nan')/11.209,float(r['pl_orbper'] or 'nan'),r['tfopwg_disp']) for r in csv.DictReader(open(H+'/../data/tess_candidates.csv'))]
for a0,b0 in ((.7,1.3),(1.3,2.0)):
    from collections import Counter; print('E TOI with P>15 d, radius %.1f-%.1f RJ:'%(a0,b0),dict(Counter(d for x,p,d in R if a0<=x<b0 and p>15)),'| P<10 d:',dict(Counter(d for x,p,d in R if a0<=x<b0 and p<10)))

print('F tilt assumption, cool + control planets')
for lo_,hi_,t in ((26.7,26.7,"tilt exactly Saturn's 26.7 deg"),(20,45,'tilt 20-45 deg'),(45,90,'tilt 45-90 deg'),(0,90,'all directions'),(10,10,'tilt 10 deg')):
    d=gain(dirs(60,lo_,hi_),SAT); out('F %s (mean ln gain %.2f)'%(t,d.mean()),full(d))
print('G table, 95 percent limit, tilt>20 isotropic, cool + control planets; light blocked: constant 0.3 0.5 1.0 | face-on 0.3 0.5, more when slanted',flush=True); TAB=[]
for ro in (1.3,1.5,1.6,1.75,2.0,2.3,2.7):
    ri=1.0 if ro<1.4 else 1.24; row=[full(gain(q,op=o,ri=ri,ro=ro))['u95'] for o in (.3,.5,1.)]+[full(gain(q,op=o,ri=ri,ro=ro,slant=True))['u95'] for o in (.3,.5)]; TAB.append([ro]+row); print('G   outer %.2f (inner %.2f): '%(ro,ri),' '.join('%.3f'%v for v in row[:3]),'|',' '.join('%.3f'%v for v in row[3:]),flush=True)
np.savetxt(H+'/../data/limits_by_ring_size.csv',np.array(TAB),delimiter=',',header='outer_edge,const0.3,const0.5,const1.0,faceon0.3,faceon0.5',comments='',fmt='%.4f'); np.savez(H+'/../data/posterior_run2.npz',ff=ff,p=base['p'])
print('RESULT run2 done')
