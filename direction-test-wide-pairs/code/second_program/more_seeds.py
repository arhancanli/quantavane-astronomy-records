# second program: more independent runs of its own simulation, to lower the noise of its template (thermal births, a up to 60 r_M)
import sys,os,time
from simulation import *
from template_fit import fit,E
f=O2=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','out','second_seeds.npz');done=dict(np.load(f)) if os.path.exists(f) else {}
P=[Pot(True),Pot(False)]
for seed in range(int(sys.argv[1]),int(sys.argv[2])):
    if str(seed) in done: continue
    t=time.time();R=[]
    for pot in P:
        rng=np.random.default_rng(seed);X,V,a=kepler(rng,12000,1.,la1=np.log(60),slope=1e-9);wa=a**-.6
        if pot.on: A=pot.both(X)[1];V*=np.sqrt(np.maximum(-(A*X).sum(0)*np.sqrt((X**2).sum(0)),.5))
        ev=evolve(pot,X,V,a,norb=150 if pot.on else 40,rng=rng);mw=np.maximum(np.mean([q[2] for q in ev],0),1e-12);R.append(fit(np.concatenate([project(rng,x,v,w/mw*wa,2) for x,v,w in ev],1)))
    done[str(seed)]=np.array(R);np.savez(f,**done);print('seed',seed,round(time.time()-t),'s',(R[0]-R[1])[3:,:2].round(3).T.tolist(),flush=True)
