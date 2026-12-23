import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from refl import *; import time; t0=time.time(); say=lambda *a:print(*a,flush=True)
D=load('dov'); Q=load('pp'); nd=D['g']==10; nq=Q['g']!=10; g=Q['g']; T=g.copy()
for v,k in((15,[15,150]),(61,[61,62,63,64,65,66]),(51,[51,57]),(100,[100,101,106])): T[np.isin(g,k)]=v
p1=Post('spa',1); p0=Post('spa',0); O=mk(Q,nq,g); OT=mk(Q,nq,T)
z=np.load(HERE+'/data/meta_match.npz'); bc=z['bc']; ma=z['ma']; L=[l.split() for l in open(G+'dov/DES-Dovekie_Metadata.csv') if l.startswith('SN:')]; h=next(l for l in open(G+'dov/DES-Dovekie_Metadata.csv') if l.startswith('VARNAMES')).split()[1:]; f=np.array([L[j][h.index('FIELD')+1] for j in ma]); deep=np.array([('3' in x) for x in f])
for nm,k in(('deep',nd&deep),('shallow',nd&~deep)):
    s=[]
    for lo,hi in((.2,.5),(.4,.7),(.5,.8),(.7,1.1)):
        q=k&(D['z']>lo)&(D['z']<hi); s.append('%.1f-%.1f %.3f'%(lo,hi,np.polyfit(D['mu'][q]*0+5*np.log10(interp(D['z'][q])@np.r_[0,REF[1:]]),bc[q],1)[0]))
    say('slope of the correction, mag per mag of faintness,',nm,'n',k.sum(),s)
for fac in(0,.25,.5,.75,.9,1,1.1,1.25,1.5): 
    d=dict(D,mu=D['mu']+(1-fac)*bc); s=mk(d,nd); say('DES correction x %.2f: DES alone %+.2f all codes %+.2f all real telescopes %+.2f'%(fac,score(p1,p0,s),score(p1,p0,Sum(s,O)),score(p1,p0,Sum(s,OT))))
# Pantheon+ correction for the others
for fac in(0,.5,1,1.5): d=dict(Q,mu=Q['mu']+(1-fac)*Q['bc']); say('Pantheon+ correction x %.1f: others codes %+.2f real telescopes %+.2f PS1+Foundation %+.2f'%(fac,score(p1,p0,mk(d,nq,g)),score(p1,p0,mk(d,nq,T)),score(p1,p0,mk(d,np.isin(g,[15,150])))))
# a correction simulated with a constant dark energy shrinks a real change by the factor 1-s
x0=p0.w@p0.x
class Q1: pass
for s in(0,.03,.05,.1,.2):
    q=Q1(); q.lw=p1.lw; q.lnZ=p1.lnZ; q.x=x0+(1-s)*(p1.x-x0); DES=mk(D,nd); say('assumed-cosmology effect s=%.2f: codes %+.2f real telescopes %+.2f'%(s,score(q,p0,Sum(DES,O)),score(q,p0,Sum(DES,OT))))
say('RESULT r6 done %.0f s'%(time.time()-t0))
