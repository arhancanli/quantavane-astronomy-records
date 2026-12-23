import sys; sys.argv=['joint.py','1']; exec(open('code/joint.py').read().split("if __name__=='__main__':\n    n=int")[0])
import csv
from scipy.integrate import solve_ivp; from scipy.optimize import brentq
Z=np.load('data/chain_1.npz'); C=Z['C'];L=Z['L']; X=C[len(C)//2:].reshape(-1,C.shape[2]); l=L[len(L)//2:].ravel()
def run(q,t0=1600.,t1=4620.):
    d=setup(q); T=d['T']; ec,om=d['ec'],d['om']; m=np.array([d['MA'],d['MB'],d['MC']]); Mt=m.sum(); inc=np.arccos(d['cosi']); G=GM
    # outer relative vector (AB minus C): u=pi/2 at T
    p=d['ao']*(1-ec**2); nu=np.pi/2-om; r=p/(1+ec*np.cos(nu)); h=np.sqrt(G*Mt*p); u=np.pi/2; vr=G*Mt/h*ec*np.sin(nu); vt=h/r
    e1=np.array([1,0,0.]); e2=np.array([0,np.cos(inc),np.sin(inc)]); R0=r*(np.cos(u)*e1+np.sin(u)*e2); V0=vr*(np.cos(u)*e1+np.sin(u)*e2)+vt*(-np.sin(u)*e1+np.cos(u)*e2)
    # inner (A minus B)
    ii=np.arccos(d['cin']); O=d['dOm']; f1=np.array([np.cos(O),np.sin(O),0]); f2=np.array([-np.sin(O)*np.cos(ii),np.cos(O)*np.cos(ii),np.sin(ii)]); ui=np.pi/2+2*np.pi*(T-Ti)/Pi; vi=2*np.pi*d['ai']/Pi; ri=d['ai']*(np.cos(ui)*f1+np.sin(ui)*f2); vii=vi*(-np.sin(ui)*f1+np.cos(ui)*f2)
    MAB=m[0]+m[1]; cAB,vAB=R0*m[2]/Mt,V0*m[2]/Mt; cC,vC=-R0*MAB/Mt,-V0*MAB/Mt; y0=np.concatenate([cAB+ri*m[1]/MAB,cAB-ri*m[0]/MAB,cC,vAB+vii*m[1]/MAB,vAB-vii*m[0]/MAB,vC])
    def rhs(t,y):
        a,b,c=y[0:3],y[3:6],y[6:9]; ab=b-a;ac=c-a;bc=c-b; x=G*ab/(ab@ab)**1.5; z=G*ac/(ac@ac)**1.5; w=G*bc/(bc@bc)**1.5; return np.concatenate([y[9:],m[1]*x+m[2]*z,-m[0]*x+m[2]*w,-m[0]*z-m[1]*w])
    fi=lambda t,y:y[0]-y[3]; fo=lambda t,y:(m[0]*y[0]+m[1]*y[3])/MAB-y[6]
    ev={'in':[], 'fr':[], 'bh':[]}
    for te in (t0,t1):
        s=solve_ivp(rhs,(T,te),y0,method='DOP853',rtol=1e-9,atol=1e-9,events=[fi,fo])
        for t,y in zip(s.t_events[0],s.y_events[0]):
            if y[2]>y[5]: ev['in'].append((t,(m[0]*y[2]+m[1]*y[5])/MAB/ (299792.458*86400/RS)))   # A behind B = primary eclipse; light travel (z away)
        for t,y in zip(s.t_events[1],s.y_events[1]): ev['fr' if y[2]>y[8] else 'bh'].append(t)
    return {k:np.array(sorted(v)) for k,v in ev.items()},d
obs=np.loadtxt('data/inner_times_421.csv',delimiter=',',skiprows=1); obs=obs[(obs[:,4]*86400<400)&(np.abs(obs[:,3])<.02)]
to=obs[:,2]+obs[:,3]; no=obs[:,1]; eo=obs[:,4]
rng=np.random.default_rng(5); import time; t0=time.time(); keep=[]
A=np.array([np.ones(len(no)),no-np.mean(no)]).T
def chi(extra=None,w=1/eo):
    B=A if extra is None else np.c_[A,extra]; c,*_=np.linalg.lstsq(B*w[:,None],to*w,rcond=None); r=(to-B@c)*w; return (r@r),c,np.linalg.inv((B*w[:,None]).T@(B*w[:,None]))
c0=chi()[0]; print('inner times used',len(no),'chi2 linear ephemeris %.1f dof %d'%(c0,len(no)-2)); 
qs=[C.reshape(-1,C.shape[2])[L.ravel().argmax()]]+list(X[rng.choice(len(X),5)])
for j,q in enumerate(qs):
    ev,d=run(q); ti=ev['in'][:,0]+ev['in'][:,1]; n=np.round((ti-Ti)/Pi); p=np.polyfit(n,ti,1); oc=ti-np.polyval(p,n); oc=np.interp(no,n,oc); c1,co,cv=chi(oc)
    fr=ev['fr']; k=np.round((fr-d['T'])/d['P']); res=fr-np.polyval(np.polyfit(k,fr,1),k); i65=np.argmin(np.abs(fr-3094.49)); i101=np.argmin(np.abs(fr-4103.46)); lin=lambda m:fr[i101]+m*(fr[i101]-fr[i65])/13
    print(f'draw {j}: e {d["ec"]:.3f} ETV semi-amplitude {86400*np.ptp(oc)/2:.0f} s (light travel {86400*np.ptp(ev["in"][:,1])/2:.0f} s), chi2 with fixed ETV {np.sum(((to-oc-A@np.linalg.lstsq(A/eo[:,None],(to-oc)/eo,rcond=None)[0])/eo)**2):.1f}, scale {co[2]:.2f}+-{cv[2,2]**.5:.2f}; front conj non-linearity rms {1440*res.std():.1f} min; Jan, Mar vs linear from the two dips {1440*(fr[i101+4]-lin(4)):.1f} {1440*(fr[i101+5]-lin(5)):.1f} min; %.0f s'%(time.time()-t0),flush=True)
    if j==0: OC0=(n,p,ti-np.polyval(p,n))
# free sine at the outer period and wrong periods
def sine(P): w=2*np.pi*(to-3094.49)/P; return np.c_[np.cos(w),np.sin(w)]
c1,co,cv=chi(sine(77.614)); print('free sine at 77.614 d: chi2 %.1f, cos %.0f+-%.0f s (light travel expected +65), sin %.0f+-%.0f s'%(c1,co[2]*86400,cv[2,2]**.5*86400,co[3]*86400,cv[3,3]**.5*86400))
Pw=1/np.linspace(1/400,1/10,3000); cw=np.array([chi(sine(P))[0] for P in Pw]); print('fraction of other periods with an equal or better chi2: %.3f'%np.mean(cw<=c1),'best',Pw[cw.argmin()],cw.min())
# Gaia own conjunctions with the full covariance
g=list(csv.DictReader(open('data/gaia_nss_two_body_orbit_421.csv')))[0]; c=[float(x) for x in g['correlations'].strip('()" ').split(',')] if g.get('correlations') else None
if c is None: r=[r for r in csv.DictReader(open('../triples/data/eb_all.csv')) if r['source_id']=='5772491919057111424'][0]; c=[float(x) for x in r['correlations'].strip('()').split(',')]
M=np.eye(12); k=0
for j in range(12):
    for i in range(j): M[i,j]=M[j,i]=c[k]; k+=1
print('corr rows 5..11 (assumed P,Tp,e,...):'); print(np.round(M[5:,5:],2))
G=lambda n:(float(g[n]),float(g[n+'_error'])); P_,Tp,e_,w_=G('period'),G('t_periastron'),G('eccentricity'),G('arg_periastron')
ix=[5,6,7,11]; S=np.array([P_[1],Tp[1],e_[1],np.radians(w_[1])]); cov=M[np.ix_(ix,ix)]*np.outer(S,S); print('eig',np.round(np.linalg.eigvalsh(M[np.ix_(ix,ix)]),4)); s=rng.multivariate_normal([P_[0],Tp[0],e_[0],np.radians(w_[0])],cov,20000,check_valid='ignore'); s=s[(s[:,2]>0)&(s[:,2]<.9)]
def conj(s,u): nu=u-s[:,3]; E=2*np.arctan(np.sqrt((1-s[:,2])/(1+s[:,2]))*np.tan(nu/2)); return 936.875+s[:,1]+s[:,0]*(E-s[:,2]*np.sin(E))/2/np.pi
for lab,u in (('u=90 (pair behind = third star in front, if omega is not flipped)',np.pi/2),('u=270',-np.pi/2)):
    t=conj(s,u)
    for d_,nm in ((3094.49,'S65 centre-of-mass'),(4103.46,'S101 centre-of-mass')): k=np.round((d_-np.median(t))/P_[0]); z=(d_-t)-k*s[:,0]; z=(z+38.8)%77.6-38.8; print(lab,nm,'dip minus Gaia: median %.1f d, 16-84%% %.1f .. %.1f'%(np.median(z),*np.percentile(z,[16,84])))
