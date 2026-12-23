"""How many supernovae in the southern sky would decide? Third program's geometry, no measured brightness used.
Artificial supernovae below declination -30, more than 10 degrees from the galactic plane, with the redshifts of the 867, a total scatter of 0.15 mag
(and 200 km/s random), with their own free zero point and slope. Printed: error of the speed of the 200 Mpc/h sphere along the printed direction (noise and window),
and by how many errors the printed flow (419 +- 36) and the galaxy map with its external flow (151 +- 23) are then apart."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from third_lib import *
t=pd.read_pickle(B+'work/sample.pkl'); A=main(t); rg=np.random.default_rng(3); SC=.15
print('of the 867 below declination -30: %d (%s); below -20: %d; ZTF below -20: %d'%((A.de<-30).sum(),A.sv[A.de<-30].value_counts().to_dict(),(A.de<-20).sum(),((A.de<-20)&(A.sv=='ZTF')).sum()))
print('published: speed the map with external flow gives 151, printed 419')
def south(n):
    ra=rg.random(20*n)*360; de=np.degrees(np.arcsin(-1+rg.random(20*n)*.5)); P=SkyCoord(ra*u.deg,de*u.deg).galactic; k=np.flatnonzero(np.abs(P.b.deg)>10)[:n]; zc=rg.choice(A.zc.values,n)
    return pd.DataFrame(dict(sv='SOUTH',l=P.l.deg[k],b=P.b.deg[k],zc=zc,de=de[k]))
class Geo(Sky):
    def __init__(s,d,extra=None):
        """d: places, survey, redshift, out = variance without velocities"""
        s.N=len(d); s.n=gx(d.l.values,d.b.values); s.zc=d.zc.values; s.r=dist(s.zc); s.F=k5*c*(1+s.zc)/(100*Hof(s.zc)*s.r)/c; s.y=np.zeros(s.N); s.ss=200.; s.out=d.out.values; X=[]
        for v in pd.unique(d.sv): m=(d.sv==v).values*1.; X+=[m,m*(s.zc-.04)*50]
        s.X=np.array(X).T if extra is None else np.hstack([np.array(X).T,extra]); s.L=cov(s.n,s.r); s.FF=np.outer(s.F,s.F)
    def basis(s):
        if not hasattr(s,'Z'): Q=np.linalg.qr(s.X,mode='complete')[0]; s.Z=Q[:,np.linalg.matrix_rank(s.X):]
        return s.Z
def err(d,**k): s=Geo(d,**k); U,E,O=s.sphere(); return float(np.sqrt(AX@E@AX))
def line(tag,n,e): a=np.sqrt(e*e+36**2+23**2); print('%-46s south %4d error %3.0f km/s, 419 and 151 apart by %.1f errors'%(tag,n,e,268/a),flush=True)
S0=Sky(A); a=A[['sv','l','b','zc','de']].copy(); a['out']=S0.out; free=lambda d:np.where(d.sv=='ZTF',np.sin(np.radians(d.de)),0.)[:,None]
line('867 as they are',0,err(a)); line('867, slope with declination of ZTF free',0,err(a,extra=free(a)))
print('--- a southern sample below declination -30 with its own zero point and slope')
for n in (200,800,1500):
    e1=[]; e2=[]
    for rep in range(3 if n<=400 else 1):
        q=south(n); q['out']=SC**2; e1.append(err(q))
        if n<=800: d=pd.concat([a,q],ignore_index=True); e2.append(err(d,extra=free(d)))
    line('southern sample alone',n,np.mean(e1))
    if e2: line('867 (slope of ZTF free) and the southern sample',n,np.mean(e2))
print('--- one survey of the whole sky, one zero point and slope, nothing else used; second line: with a free slope with sin(declination), constant in magnitude')
def sky(n,lo=-90,hi=90):
    a0,a1=np.sin(np.radians([lo,hi])); ra=rg.random(9*n)*360; de=np.degrees(np.arcsin(a0+rg.random(9*n)*(a1-a0))); P=SkyCoord(ra*u.deg,de*u.deg).galactic; k=np.flatnonzero(np.abs(P.b.deg)>10)[:n]; assert len(k)==n
    return pd.DataFrame(dict(sv='SKY',l=P.l.deg[k],b=P.b.deg[k],zc=rg.choice(A.zc.values,n),de=de[k],out=SC**2))
for nm,lo,hi in (('whole sky',-90,90),('declination -75 to +5',-75,5)):
    for n in (250,500,1000,2000):
        R=[]
        for rep in range(4 if n<=500 else 1): q=sky(n,lo,hi); R.append(((q.de<-30).sum(),err(q),err(q,extra=np.sin(np.radians(q.de.values))[:,None]) if n<=1000 else np.nan))
        k,e1,e2=np.mean(R,0); line('%s, %d supernovae'%(nm,n),round(k),e1)
        if n<=1000: line('%s, %d, slope with declination free'%(nm,n),round(k),e2)
print('RESULT south done')
