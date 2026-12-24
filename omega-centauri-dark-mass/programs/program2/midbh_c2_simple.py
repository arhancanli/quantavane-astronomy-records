"""The simple argument: (1) every one of A,C,D,E,F must be bound -> least mass M_min(size); (2) cluster stars that fall through the well
of that mass become fast too: least number of stars faster than 70 km/s at 1-10 arcsec, with NO bound star at all, against the number seen."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from midbh_c2_fit import *
from scipy.stats import poisson
cen=cgrid(-1.4,1.4,-1.4,1.4,.05); lp=(cen**2).sum(1)
st={n:(np.where(dd.o['ID']==dd.los[n][0])[0][0]) for n in 'ACDEFK'}
def vz2(n,nsig,f=1.5):   # smallest |vz| allowed at nsig
    v,e=dd.los[n][1]-VS,dd.los[n][2]*(f if n!='F' else 1)
    if n=='E': v,e=25.6,8.
    return max(abs(v)-nsig*e,0)**2
def psi(r,a,shape): return -dark(r,1.,a,shape)
def mmin(a,shape,stars,vesc,nsig,use_z=True,pr=False,maxd=1e9):
    M=np.zeros(len(cen))
    for n in stars:
        j=st[n]; R=np.hypot(dd.x[j]-cen[:,0],dd.y[j]-cen[:,1])*PC; v2=max(dd.v[j]-nsig*dd.e[j],0)**2+(vz2(n,nsig) if use_z else 0)
        M=np.maximum(M,np.maximum(v2-vesc**2,0)/2/psi(np.maximum(R,1e-5),a,shape))
    M=np.where(lp<maxd**2,M,9e9); k=M.argmin(); return M[k],cen[k]
k=dd.P1&(dd.r<10)&(dd.r>=1); X,Y,Vv=dd.x[k],dd.y[k],dd.v[k]
print('seen at 1-10 arcsec (AvdM10): n %d, v>70: %d, v>66: %d, v>75 %d ; foreground expected v>70: %.2f'%(k.sum(),((Vv>70)&(Vv<300)).sum(),((Vv>66)&(Vv<300)).sum(),((Vv>75)&(Vv<300)).sum(),qf*230/300*k.sum()))
def nfast(M,a,shape,vesc,sig,vt=70.):
    cl=Cluster(vesc,sig); T,N=tables(cl,M,a,shape); P=T[:,:,0]*2.5; P=P/P.sum(1,keepdims=True); f=P[:,VG>vt].sum(1); R=np.hypot(X,Y); return np.interp(np.log(R),np.log(RG),f).sum()
print('least mass by star set, point mass:')
for nm,s,z in (('5 stars, sky speeds only (H24 8.2e3)','ACDEF',False),('5 stars, with LOS','ACDEF',True),('A,C','AC',True),('A,C,K','ACK',True),('C only LOS, no A','CDEF',True),('no C','ADEF',True),('all+K','ACDEFK',True)):
    print('  %-38s'%nm,' vesc62: '+' '.join('%dsig %.3g at (%.2f,%.2f)'%(q,*((lambda t:(t[0],*t[1]))(mmin(1e-6,'plummer',s,62.,q,z)))) for q in (0,1,2)),' vesc68: %.3g, 2sig %.3g'%(mmin(1e-6,'plummer',s,68.,0,z)[0],mmin(1e-6,'plummer',s,68.,2,z)[0]))
for shape in ('plummer','hernquist','jaffe'):
    print(shape,': half-mass radius rh | M_min (2 sigma low speeds, vesc 68) | number of cluster stars above 70 km/s at 1-10" at that mass | chance to see <=3 (with 1.7 foreground)')
    for rh in (.003,.013,.026,.04,.06,.09,.13,.2,.4,.8,2.4):
        a=rh/1.305 if shape=='plummer' else rh/2.414 if shape=='hernquist' else rh
        M,c=mmin(a,shape,'ACDEF',68.,2.); M0,_=mmin(a,shape,'ACDEF',62.,0.); n=nfast(M,a,shape,68.,21.5); n2=nfast(M0,a,shape,62.,20.5); bgx=qf*230/300*k.sum()
        print('  rh %.3f a %.4f  M_min %.3g (cen %.2f %.2f) N %.1f p %.2g || nominal speeds, vesc 62: M_min %.3g N %.1f p %.2g'%(rh,a,M,*c,n,poisson.cdf(3,n+bgx),M0,n2,poisson.cdf(3,n2+bgx)))
