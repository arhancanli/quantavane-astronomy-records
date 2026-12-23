"""nature's own law R_wall = C (1-e_out)^-a (1+e_in)^b, and the wall of MA01, V22, EK95 in one frame (same 399 stars, same shuffles)"""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import formfit as FF, fitA as FA
from lib import *
rng=np.random.default_rng(12); g=FA.g; P1,e1,P2,e2,see=FA.P1,FA.e1,FA.P2,FA.e2,FA.see; n=len(P1); T=[(rng.permutation(n)) for _ in range(40)]; i=np.tile(np.arange(n),40); j=np.concatenate(T); ok=(np.abs(1/P1[i]-1/P2[j])>.0015)&(P2[j]/P1[i]>1.3); i,j=i[ok],j[ok]
def one(al,be):
    h=lambda eo,ei:-al*np.log10(1-eo)+be*np.log10(1+ei)+.7; x=np.log10(P2/P1)-h(e2,e1); s=np.hypot(.005,al*see/(1-e2)/2.3026); F,r=FF.go(x,s,np.log10(P2[j]/P1[i])-h(e2[j],e1[i]),(-.12,-.05,0.,.05)); return r.fun,10**(r.x[0]+.7)
for be in (0.,.6,1.2): print('b',be,' '.join('a%.1f:%.1f(C%.2f)'%(al,*one(al,be)) for al in (1.5,1.8,2.,2.2,2.4,2.6)),flush=True)
