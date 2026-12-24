# program 2, written apart from program 1: joint fit of Gaia elements (as data with covariance) and APOGEE visits.
# velocity = numerical time derivative of the line-of-sight coordinate of the orbit; bisection Kepler solver; evidence from chi2 differences
import csv,json,sys,math
import numpy as np
from scipy.optimize import least_squares
S=sys.argv[1]; pre={'A':('data/el_','data/visits_blind.csv','data/visits_rv.csv'),'B':('data/elB_','data/visitsB_blind.csv','data/visitsB_rv.csv')}[S]
T=[t for t in json.load(open(f'data/test_{S}.json')) if t['D']>=3]; AU=149597870.7
el={}
for f in ('main','supp'):
    try:
        for r in csv.DictReader(open(pre[0]+f+'.csv')): el[(r['source_id'],r['solution_type'])]=r
    except FileNotFoundError: pass
V={}
for a,b in zip(open(pre[1]).read().splitlines()[1:],open(pre[2]).read().splitlines()[1:]):
    a=a.split(','); b=b.split(',')
    if a[2] and b[2] and 0<float(a[2])<2: V.setdefault(a[0],[]).append((float(a[1]),float(b[2]),math.hypot(3.5*float(a[2])**1.2,.072)))
def Ean(M,e):
    M=M%(2*math.pi); lo=np.zeros_like(M); hi=np.full_like(M,2*math.pi)
    for _ in range(52): m=(lo+hi)/2; g=m-e*np.sin(m)>M; hi=np.where(g,m,hi); lo=np.where(g,lo,m)
    return (lo+hi)/2
def z(t,p):  # line-of-sight coordinate in AU of the light centre: X,Y in the orbit plane, then the sine of the tilt
    a,plx,i,e,w,P,T0=p; E=Ean(2*math.pi*(t-2457936.875-T0)/P,e); X=np.cos(E)-e; Y=math.sqrt(1-e*e)*np.sin(E)
    return a/plx*math.sin(i)*(X*math.sin(w)+Y*math.cos(w))
def vel(t,p): h=.01*min(1.,p[5]/50); return (z(t+h,p)-z(t-h,p))/(2*h)*AU/86400
L12='ra dec parallax pmra pmdec semi_major_axis arg_periastron pos_ascending_node inclination eccentricity period t_periastron'.split()
L17='ra dec parallax pmra pmdec a_thiele_innes b_thiele_innes f_thiele_innes g_thiele_innes eccentricity period t_periastron semi_major_axis arg_periastron pos_ascending_node inclination astrometric_jitter'.split()
W='semi_major_axis parallax inclination eccentricity arg_periastron period t_periastron'.split()
res={}
for q in T:
    r=el[(q['sid'],q['st'])]; o=L17 if q['st']=='OrbitalAlternative' else L12
    if r['subtype'] not in('Elliptical','',None) or q['st']=='AstroSpectroSB1': 
        if q['st']!='AstroSpectroSB1': continue
        o=L12[:9]+['semi_amplitude_primary','center_of_mass_velocity']+L12[9:]
        if r['subtype']!='Elliptical': continue
    c=[float(x) for x in r['correlations'].strip('()[]{} "').split(',')]; n=len(o); C=np.eye(n); iu=[(i,j) for j in range(n) for i in range(j)]
    if len(iu)!=len(c): continue
    for (i,j),x in zip(iu,c): C[i,j]=C[j,i]=x
    ix=[o.index(k) for k in W]; sc=np.array([1,1,math.pi/180,1,math.pi/180,1,1]); mu=np.array([float(r[k]) for k in W])*sc; sd=np.array([float(r[k+'_error']) for k in W])*sc
    Cs=C[np.ix_(ix,ix)]; w,U=np.linalg.eigh(Cs); w=np.maximum(w,1e-6); Wh=(U/np.sqrt(w)).T
    d=np.array(V[q['ap']]); t,v,s=d.T
    def fit(f):
        best=None
        for sg in ((1,-1) if f!=0 else (1,)):
            def R(y):
                p=mu+sd*y[:7]; p=np.array([max(p[0],1e-4),max(p[1],1e-3),p[2],min(max(p[3],0),.985),p[4],max(p[5],.2),p[6]]); m=(f if f is not None else math.exp(y[7]))*sg*vel(t,p) if f!=0 else 0*t
                k=1/s**2; g=((v-m)*k).sum()/k.sum(); return np.r_[(v-m-g)/s,Wh@y[:7],([y[7]/3] if f is None else [])]
            for st in (0.,): 
                u=least_squares(R,np.zeros(8 if f is None else 7),method='trf',x_scale=1.0,max_nfev=300)
                if best is None or 2*u.cost<best[0]: best=(2*u.cost,sg,u.x,u.jac)
        return best
    b1=fit(1.); b0=fit(0.); bf=fit(None); p=mu+sd*b1[2][:7]; J=np.linalg.pinv(b1[3].T@b1[3]); Jf=np.linalg.pinv(bf[3].T@bf[3]); f=math.exp(bf[2][7]); sf=f*math.sqrt(max(Jf[7,7],0))
    M1=q['M1']; m2s=[]
    rng=np.random.default_rng(7); Y=rng.multivariate_normal(b1[2][:7],J[:7,:7],3000)
    for y in Y:
        pp=mu+sd*y; aa=pp[0]/pp[1]; m1=max(rng.normal(M1,q['M1e']),.05); g=aa**3/(max(pp[5],.2)/365.25)**2 if aa>0 else 0
        lo,hi=0.,20.
        for _ in range(45):
            x=(lo+hi)/2
            if x**3/(m1+x)**2>g: hi=x
            else: lo=x
        m2s.append(lo*1047.57)
    a,m,b=np.percentile(m2s,[16,50,84]); res[q['sid']+'|'+q['st']]=dict(chi1=b1[0],chi0=b0[0],dchi=b0[0]-b1[0],f=f,sf=sf,m2=m,lo=a,hi=b,n=len(t),sign=b1[1])
json.dump(res,open(f'data/second_{S}.json','w')); print('RESULT second',S,len(res),'of',len(T))
