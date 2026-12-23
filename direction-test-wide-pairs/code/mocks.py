"""Artificial skies on the real positions and errors -> how much of a QUMOND effect the estimator returns.  usage: mocks.py POPULATION HIDDEN_FRACTION N [template]"""
import sys,time
from direction import *
pop,fh,n=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]);tn=sys.argv[4] if len(sys.argv)>4 else 'main';f=os.path.join(O,f'mock_{pop}_{fh:g}'+('' if tn=='main' else '_T'+tn)+'.npz')
if not os.path.exists(f):
    t=time.time();W=read('wide');T=template(tn);J=jtable(pop);r=[];d=[]
    for i in range(n):
        Q=mocksky(W,J,np.random.default_rng(500+i),fh,.005);r.append(both(Q,T)[0]);k=(Q['s']>9400)&(Q['s']<5e4);Z=frame(Q);a=np.degrees(np.arctan2(abs((Q['n']*Z[1]).sum(1)),abs((Q['n']*Z[0]).sum(1))))[k];v=Q['vt'][k]
        d.append((np.median(v[a<30]**2)-np.median(v[a>60]**2))/np.median(v)**2)
    r=np.array(r);h=np.histogram(Q['vt'],np.linspace(0,2,11))[0]/len(Q['vt']);np.savez(f,r=r,D=np.array(d),hist=h)
    print(pop,fh,tn,'n',n,round(time.time()-t),'s mean',r.mean(0).round(3),'+-',(r.std(0)/n**.5).round(3),'scatter',r.std(0).round(3),'D',np.mean(d).round(3),flush=True)
