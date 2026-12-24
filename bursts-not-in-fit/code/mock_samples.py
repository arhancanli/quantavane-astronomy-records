# mock_samples.py CELL [number]: artificial samples at the redshifts of the real bursts, with known share, fitted with share_fit exactly like the real ones
# gas: two correlated log-normal parts with the widths of the simulation (needs external/tng_params_new.npy), mean tied to share x g(z)
import sys,os,subprocess,zlib
import numpy as np
from scipy.special import gammaincc,gamma
from share_common import *
#        name                    share  losses                       growth  gas in halos
CELLS={'none_90':              (.90,  (),                           0,      .165),
       'telescope_90':         (.90,  ('dm',),                      0,      .165),
       'telescope3_90':        (.90,  ('dm3',),                     0,      .165),
       'hosts_90':             (.90,  ('host','drop'),              0,      .165),
       'losses_90':            (.90,  ('dm','host','drop'),         0,      .165),
       'growth_90':            (.90,  (),                           1,      .165),
       'full_70':              (.70,  ('dm','host','drop'),         1,      .165),
       'full_80':              (.80,  ('dm','host','drop'),         1,      .165),
       'full_90':              (.90,  ('dm','host','drop'),         1,      .165),
       'full_100':             (1.00, ('dm','host','drop'),         1,      .165),
       'full_110':             (1.10, ('dm','host','drop'),         1,      .165),
       'none_70':              (.70,  (),                           0,      .165),
       'none_100':             (1.00, (),                           0,      .165),
       'full_90_smooth':       (.90,  ('dm','host','drop'),         1,      .055),
       'full_70_smooth':       (.70,  ('dm','host','drop'),         1,      .055),
       'full_80_smooth':       (.80,  ('dm','host','drop'),         1,      .055),
       'full_90_clumpy':       (.90,  ('dm','host','drop'),         1,      .33),
       'none_90_hostC25':      (.90,  (),                           2,      .165),
       'full_90_hostC25':      (.90,  ('dm','host','drop'),         3,      .165)}
for _t in (70,80,90,100): CELLS['strict_%d'%_t]=CELLS['full_%d'%_t]                      # the same for the strict list of 60 bursts
LIST=lambda cell: rows(lambda r:r['strict']=='1') if cell.startswith('strict') else rows()
# smearing in ms per 1000 pc/cc, sampling in ms, fluence limit in Jy ms for a 1 ms burst
TL={'CHIME':(.94,.98,5.),'ASKAP':(6.5,1.2,4.4),'DSA':(.74,.26,1.9),'MeerKAT':(.85,.31,.3),'VLA':(1.,10.,.2)}
def lumdist(z): return (1+z)*4431.*quad(lambda x:1/np.sqrt(.6889+.3111*(1+x)**3),0,z)[0]*3.0857e24
def found(tel,z,D,w0):
    """part of the bursts that is found: energies E^-2.2 with an exponential end at 10^41.7 erg, limit growing as the root of the smeared width"""
    k,s,F=TL[tel]; w=np.sqrt(w0*w0+s*s+(k*D/1000)**2); x=4*np.pi*lumdist(z)**2*F*1e-26*1e9*np.sqrt(w)/(1+z)**2/10**41.7; a=1.2
    return np.maximum(0,(x**-a*np.exp(-x)-(x**(1-a)*np.exp(-x)-gamma(2-a)*gammaincc(2-a,x))/(a-1))/a)
def draw(cell,NM,rng):
    share,loss,grow,part=CELLS[cell]; R=LIST(cell); tab=simtable(); out=np.zeros((NM,len(R))); N=60000
    for i,r in enumerate(R):
        z=float(r['redshift']); disc=float(r['disc_ne2001']); lim=float(r['search_limit']); g=g_all(z); _,_,sX,sI,rho=tab(z)
        t=rng.standard_normal(N); q=rho*t+np.sqrt(1-rho*rho)*rng.standard_normal(N)
        cos=share*g*(part*np.exp(sX*t-sX*sX/2)+(1-part)*np.exp(sI*q-sI*sI/2)); h=rng.standard_normal(N)
        mu,sg=(4.90,.53) if grow>=2 else (4.6,.9)
        host=np.exp(mu-.25+sg*h)*(1+z)**.08 if grow in(1,3) else np.exp(mu+sg*h)/(1+z)
        D=cos+host+disc*(1+.1*rng.standard_normal(N))+30+15*rng.standard_normal(N); w=np.ones(N); w0=np.exp(rng.normal(0,.9,N))
        if 'dm' in loss: w=w*found(r['telescope'],z,np.maximum(D,1),w0)
        if 'dm3' in loss: w=w*found(r['telescope'],z,np.maximum(D,1),w0)**3
        if 'host' in loss: w=w*(1/(1+np.exp(-(h+1.0)/.5)))**min(z/.4,1.5)             # small host parts (small, faint hosts) lost with distance
        if 'drop' in loss: w=w*np.where(cos+host>1.6*.9*g+250,.5,1.)                     # half of the very dispersed ones lost in the search for the host
        w=w*(D>disc+5)*(D<lim); out[:,i]=rng.choice(D,NM,p=w/w.sum())
    return out
if __name__=='__main__':
    cell=sys.argv[1]; NM=int(sys.argv[2]) if len(sys.argv)>2 else 200; rng=np.random.default_rng(20261224+zlib.crc32(cell.encode())%100000)
    lst=os.path.join(TMP,'list_%s.in'%cell); write_list(lst,LIST(cell)); D=draw(cell,NM,rng); fn=os.path.join(TMP,'mock_%s.txt'%cell); np.savetxt(fn,D,fmt='%.2f')
    o=subprocess.run([FIT,lst,'batch','4000','samples='+fn]+FREE.split()+['seed=5'],capture_output=True,text=True).stdout.strip().split('\n')
    F=np.array([[float(x) for x in l.split()] for l in o if l[0].isdigit()]); assert len(F)==NM and o[-1].startswith('RESULT'),(len(F),o[-1])
    np.savetxt(os.path.join(DATA,'samples','%s.csv'%cell),F[:,1:5],fmt='%.4f',delimiter=',',header='fitted share (median),16 percent,84 percent,5 percent',comments='')
    m,lo,hi,l5=F[:,1:5].T; T=CELLS[cell][0]
    print('RESULT %-16s true share %.2f samples %d | fitted median %.3f +- %.3f, scatter %.3f | half width of one fit %.3f | true value inside the 68 percent range %.2f, above the 5 percent mark %.2f | highest %.2f'%(cell,T,NM,np.median(m),1.25*m.std()/NM**.5,m.std(),(hi-lo).mean()/2,((lo<T)&(T<hi)).mean(),(l5<T).mean(),m.max()),flush=True)
