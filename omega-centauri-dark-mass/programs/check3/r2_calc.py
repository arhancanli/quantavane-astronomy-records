"""Second reader's own short calculation (no code of the lane): lifetimes, mixtures, refill, escape speed needed, bend of star A."""
import numpy as np, csv
rng=np.random.default_rng(1); G=4.30091e-3; My=.97779; AU=206264.8; pc=5430/AU
def trh(M,r,m,L=.4): N=M/m; return .14*N/np.log(L*N)*np.sqrt(r**3/G/M)*My
# Maoz eq 4 against the paper's form
M,r,m=4e4,.026,20.; rho=(M/2)/(4/3*np.pi*r**3); print('eq4 %.2f Myr, 300 trh %.2f'%(4.3e4*(M/2/m)*np.log(.8*M/2/m)*(rho/1e8)**-.5/1e6,300*trh(M,r,m)))
rows=list(csv.DictReader(open('tables/cost_grid.csv')))
from scipy.interpolate import RegularGridInterpolator as RI
def grid(p,v,s):
    q=[x for x in rows if (x['program'],x['version'],x['shape'])==(p,v,s)]; Ms=sorted({float(x['mass_suns']) for x in q}); R=sorted({float(x['half_mass_radius_pc']) for x in q})
    A=np.full((len(Ms),len(R)),999.)
    for x in q: A[Ms.index(float(x['mass_suns'])),R.index(float(x['half_mass_radius_pc']))]=float(x['cost_2dlnL'] or 999)
    return np.array(Ms),np.array(R),A
for p,v,s in (('1','sky','core'),('1','jwst','core'),('2','acc','core'),('2','base','core'),('2','acc_jaffe','cusp'),('2','noA_jaffe','cusp')):
    Ms,R,A=grid(p,v,s); f=RI((np.log(Ms),np.log(R)),A); X,Y=np.meshgrid(np.linspace(np.log(Ms[0]),np.log(Ms[-1]),500),np.linspace(np.log(max(R[0],.004)),np.log(R[-1]),500),indexing='ij'); Q=f((X,Y)); M,r=np.exp(X),np.exp(Y); ok=Q<5.41
    enc=M*r/(r+.03)*0+(M*.03/(.03+r) if s=='cusp' else M*.03**3/(.03**2+(r/1.305)**2)**1.5)
    o=[(m,round(float((300*trh(M,r,m))[ok].max()),1)) for m in (20,5,1.4,.6,.1,.04)]; big={x:round(float(Q[r>=x].min()),1) for x in (.1,.13)}
    print(p,v,s,'mass %.0f-%.0f'%(M[Q<6.63].min(),M[Q<6.63].max()),'rh<%.4f'%r[ok].max(),'in .03: %.0f'%enc[Q<6.63].min(),'life',o,'cost rh>=',big,'core collapse 20/1.4: %.2f %.1f'%tuple((16*trh(M,r,m))[ok].max() for m in (20,1.4)),'cost of 100 Myr WD .6: %.1f, 1000 Myr WD: %.1f'%tuple(Q[300*trh(M,r,.6)>=t].min() for t in (100,1000)))
# mixture: Spitzer & Hart 1971 psi = <m^2.5>/<m>^2.5 ; dN/dm ~ m^-a between lo and hi
for lo,hi,a in ((5,60,2.35),(5,60,1.),(5,40,2.35),(1.4,40,2.35)):
    m=np.geomspace(lo,hi,4000); w=m**-a*np.gradient(m); w/=w.sum(); mm=(w*m).sum(); psi=(w*m**2.5).sum()/mm**2.5
    for M,r,n in ((4.1e4,.026,'core'),(4e4,.045,'cusp')): print('mixture %g-%g slope %g mean %.1f psi %.1f'%(lo,hi,a,mm,psi),n,'equal masses at the mean %.1f Myr, with psi %.1f'%(300*trh(M,r,mm),300*trh(M,r,mm)/psi))
for l in (4,5,9,40,95): print('life',l,'refill 3e4 suns: %.3g suns = %.1f clusters (3.55e6); share of 12 Gyr %.5f'%(3e4*12000/l,3e4*12000/l/3.55e6,l/12000))
print('sink back: core relaxation 4 Gyr x .5/20 = %.0f Myr, neutron stars %.0f Myr'%(4000*.5/20,4000*.5/1.4))
print('r^-2 cusp of 2.5e5 suns, half-mass 2.4 pc: inside .03 pc %.0f suns'%(2.5e5*.03/2.43))
# escape speed of the cluster needed to hold A and C with a hole of 6,000 suns
S=dict(A=(-.2596,-.0523,113.5,53.1,35.3,2.),C=(-.4751,.7263,96.8,84.7,8.2,2.2),D=(.0038,.8844,76.3,42.5,15.7,2.),E=(1.1558,-.668,65.9,25.7,7.9,2.),F=(2.14,1.1034,66.6,.3,4,2.))
X,Y=np.meshgrid(np.arange(-1.5,2.5,.02),np.arange(-1.2,1.6,.02))
def Mmin(ve,nsig):
    m=0
    for x,y,vs,vl,el,es in S.values(): v2=max(vs-nsig*es,0)**2+max(abs(vl)-nsig*el,0)**2; m=np.maximum(m,np.maximum(v2-ve**2,0)*np.hypot(X-x,Y-y)*pc/2/G)
    return m.min()
for ns in (0,2): print('speeds',-ns,'sigma: least mass at escape speed',{v:round(Mmin(v,ns)) for v in (62,68,75,80,90,100,106)})
# bend of A: point mass, bound (or cluster) star, isotropic f(E); several assumptions
def bend(star,f='const',M=(3.2e4,.15),cen=(-.15,.2,.40,.15),n=400000,ve=66.,sv=None,seed=2):
    g=np.random.default_rng(seed); x,y,vs,vl,el,es=S[star]; sl=sv or el; M=np.exp(g.normal(np.log(M[0]),M[1],n)); cx,cy=g.normal(cen[0],cen[1],n),g.normal(cen[2],cen[3],n); R=np.hypot(cx-x,cy-y)*pc
    z=10**g.uniform(-4,-.5,n); w=z.copy(); vlo=g.normal(vl,sl,n); r=np.hypot(R,z); E=(vs**2+vlo**2)/2-ve**2/2-G*M/r
    fE=np.where(E<0,1. if f=='const' else np.maximum(-E,0)**.25/1e1,0); w*=fE; a=G*M*R/r**3/3.0857e13*3.15576e7/4.74047/5.43*1e3; o=np.argsort(a); c=np.cumsum(w[o])/w.sum(); q=np.interp([.025,.16,.5,.84,.975],c,a[o]); th=np.degrees(np.arctan2(cx-x,cy-y)); 
    def ch(e): return (w*0.5*(1+np.vectorize(lambda t:np.math.erf(t))( [0])[0])).sum() if 0 else (w*(a+g.normal(0,e,n)>3*e)).sum()/w.sum()
    ot=np.argsort(th); ct=np.cumsum(w[ot])/w.sum(); qt=np.interp([.16,.5,.84],ct,th[ot]); return q,ch,qt,np.median(r)*AU,(w*r).sum()/w.sum()*AU
for nm,k in (('base',{}),('Bahcall-Wolf',dict(f='bw')),('mass 2.0e4',dict(M=(2e4,.01))),('mass 4.5e4',dict(M=(4.5e4,.01))),('wide centre .4',dict(cen=(-.15,.4,.40,.4))),('program 1 centre',dict(cen=(-.38,.2,.35,.15))),('centre AvdM',dict(cen=(0,.05,0,.05))),('Haeberle centre',dict(cen=(.0,.3,.77,.3))),('no speed',dict(sv=60.))):
    q,ch,qt,_,rm=bend('A',**k); print('A',nm,'bend x1e-3: 2.5 %.1f 16 %.1f med %.1f 84 %.1f 97.5 %.1f'%tuple(q),'east of north %.0f %.0f %.0f deg'%tuple(qt),'3sig now %.2f, 2028 %.2f'%(ch(9.1),ch(9.1/2.5)))
q,ch,qt,_,rm=bend('C'); print('C base',q.round(1),qt.round(0),'%.2f %.2f'%(ch(22.8),ch(22.8/2.5)))
