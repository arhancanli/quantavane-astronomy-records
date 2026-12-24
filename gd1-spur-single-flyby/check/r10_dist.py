"""Exploratory: is the spur farther than the stream? Shift in distance modulus that puts the comoving spur stars on the colour-magnitude line of the main stream (Pan-STARRS g, r of the public table)."""
from r5_data import *; D,T,k=setup(); x=D['p1']; X={l.split()[0]:[float(v) for v in l.split()[3:5]] for l in open(L+'/data/tpw_strip.txt')}; gr=np.array([X[i] for i in D['id']]); g,r=gr.T; c=g-r; dm=.000244*x**2+.02441*x+14.98; M=g-dm
mv=(np.abs(D['a'])<np.hypot(.25,2*np.sqrt(D['v1'])))&(np.abs(D['b'])<np.hypot(.15,2*np.sqrt(D['v2']))); st=mv&(np.abs(D['d'])<.3)&(x>-60)&(x<-15); sp=mv&(D['d']>.62)&(D['d']<1.85)&(x>-36)&(x<-26.5); rng=np.random.default_rng(3)
fm=(M>3.6)&(M<6.1); print('main sequence stars: stream',(st&fm).sum(),'spur',(sp&fm).sum(),' colour range',c[st&fm].min().round(2),c[st&fm].max().round(2))
def ridge(s): p=np.polyfit(M[s],c[s],3); 
def fitr(s):
    u=s.copy()
    for _ in range(6): p=np.polyfit(M[u],c[u],3); q=c-np.polyval(p,M); sg=.02+.0*M; u=s&(np.abs(q)<.09)
    return p
p=fitr(st&fm); q=c-np.polyval(p,M)
def shift(idx,p):   # distance modulus shift that minimises the scatter in colour, weights from the growth of the scatter with magnitude
    best=None
    for d in np.arange(-.6,.601,.01): z=c[idx]-np.polyval(p,M[idx]-d); w=1/np.interp(M[idx],[3.6,5,6.1],[.022,.03,.05])**2; f=np.minimum(z*z*w,9).sum(); best=(f,d) if best is None or f<best[0] else best
    return best[1]
S=np.where(sp&fm)[0]; near=np.where(st&fm&(x>-36)&(x<-26.5))[0]; b=[shift(rng.choice(S,len(S)),p) for _ in range(200)]; n=[shift(rng.choice(near,len(S)),p) for _ in range(200)]
print('spur shift %.3f +- %.3f mag'%(shift(S,p),np.std(b)),'| stream at the same phi1 %.3f, scatter for the same number of stars %.3f'%(shift(near,p),np.std(n)))
d=shift(S,p)-shift(near,p); e=np.hypot(np.std(b),np.std(n)*np.sqrt(len(S)/len(near))); print('spur minus stream %.3f +- %.3f mag = %.0f +- %.0f pc at 7.7 kpc'%(d,e,d*.4605*7700,e*.4605*7700))
