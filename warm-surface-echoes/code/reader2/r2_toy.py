"""Two small questions. (1) Is 'found/true = 0.90-1.00' a loss of echo or only the bias of an averaged likelihood at low loudness? Toy: white noise, delay prior of independent steps, phase free, echo 0.3, the eight loudest events.
(2) How much louder is a warm echo when the barrier factor is left out (as in 2301.00025)?"""
import json,os,numpy as np
from scipy.special import i0e
H=os.path.dirname(os.path.abspath(__file__))+'/'; E=H+'../../'; rg=np.random.default_rng(8); AF=np.linspace(0,.6,61); al=[]
for n in 'GW250114_082203 GW240920_124024 GW230814_230901 GW250207_115645 GW231226_101520 GW241127_061008 GW240621_195059 GW240615_113620'.split():
    J=json.load(open(E+f'map/out/{n}.json')); r=J['rho']['int+']; m=max(3,int(round(4*J['spread']*J['dt_planck']/.010))) if J['spread']<.5 else 5; R=[]
    for _ in range(400):
        z=(rg.normal(size=m)+1j*rg.normal(size=m)); z[m//2]+=.3*r*np.exp(2j*np.pi*rg.random()); q=abs(z); L=[np.log(np.mean(np.exp(np.log(i0e(x*r*q))+x*r*q-(x*r)**2/2))) for x in AF]; R.append(AF[int(np.argmax(L))]/.3)
    al+=R; print('%-18s loudness of a full echo %.1f, steps %d: median found/true %.2f'%(n,r,m,np.median(R)))
print('toy, all eight: median found/true %.2f (lane 0.90 to 1.00)'%np.median(al))
src=open(H+'r2_filter.py').read().split('def trace(')[0]; G_=dict(__name__='x',__file__=H+'r2_filter.py'); exec(compile(src,'f','exec'),G_)
f,h,o,Y,S,band,T,K,bar,M,a=(G_[k] for k in 'f h o Y S band T K bar M a'.split()); G=G_['G']
def loud(k): return np.sqrt(sum(4*np.sum(abs(np.where(band,o[d][0]*h*k,0))**2/S[d])/T for d in Y))
k=K(f,M,a,1); b=np.maximum(bar(2*np.pi*f*M*G,a,False),1e-6); print('GW250114: full echo with the barrier %.1f, without it %.1f: factor %.2f'%(loud(k),loud(k/b),loud(k/b)/loud(k))); print('RESULT toy done')
