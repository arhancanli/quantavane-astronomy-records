import json,numpy as np,sys; sys.path.insert(0,'code'); from common import *
I=json.load(open('data/inner_421.json')); Pi,Ti=I['P'],I['T0']; d1,d2=3094.65,4103.66
iv=[];tt=[]
for s in SECS:
    o=load('421256472',s); t=o['t']; f=o['f']; k=np.floor(t/.1); u,c=np.unique(k,return_counts=True); tt+=list(u*.1+.05)
tt=np.array(tt)
def cov(x,h=.15): return np.sum(np.abs(tt-x)<h)>=2
print('all outer periods P=(d2-d1)/n that fit both dips; a dip must not be missing in covered data')
ok=[]
for n in range(1,300):
    P=(d2-d1)/n
    if P<8: break
    ks=[k for k in range(-int((d1-1600)/P)-1,int((4130-d1)/P)+2) if k not in (0,n)]; hit=[round(d1+k*P,2) for k in ks if cov(d1+k*P)]
    if not hit: ok.append((n,round(P,3)))
print('allowed:',ok)
P=77.616; print('front conj times with P=77.616:',[(round(d1+k*P,2),bool(cov(d1+k*P))) for k in range(-20,17)])
# coverage for the opposite conjunction as a function of phase offset
off=np.arange(0,1,.01); print('phase offsets (in 77.616 d) of the other conjunction which TESS covers at least once:'); c=[sum(cov(d1+(k+o)*P) for k in range(-20,16)) for o in off]; print(' '.join(f'{o:.2f}:{x}' for o,x in zip(off,c) if x))
# search every sector for further dips: residual from inner model, 0.3 d box
import runpy
