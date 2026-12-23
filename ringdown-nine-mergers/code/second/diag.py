# the two events that pull in opposite directions: each detector alone, other fit settings, what is left after the best relativity fit. Values printed behind the hidden offset until opened.
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from run import *
os.makedirs(D+'/diag',exist_ok=True)
for n in sys.argv[1:]:
    d=load(n); z=np.load(f'{D}/on_{n}.npz'); b=z['best']; wv=Wave(T); L=Like(d,wv,4,[(-1.2,.12)]*2); out=[]; M=mtot(b[:1],b[1:2])
    for k,(t,y,Li) in enumerate(L.W):
        h=wv.modes(M,b[1:2],b[2:3],np.zeros(1),np.zeros(1),(t-b[3+k])[None,:])[0]; X=np.array([Li@h.real,Li@h.imag]).T; c=np.linalg.lstsq(X,y,rcond=None)[0]; r=y-X@c; w=[(-1.2,-.4),(-.4,-.1),(-.1,-.03),(-.03,0),(0,.02),(.02,.05),(.05,.12)]; out.append([(round(float((r[(t>=a)&(t<e)]**2).sum()),0),int(((t>=a)&(t<e)).sum())) for a,e in w])
        t2,yy,_=d[k].stream(4); q=[]                       # loudest whitened stretches within 4 s, data itself
        for a in np.arange(-5,5,.1): ta,ya,_=d[k].white(4,a,a+.1); q.append((float((ya**2).mean()),round(float(a),1)))
        print(n,('H1','L1')[k],'residual sum of squares, samples per window (expected about 0.78 per sample):',out[-1],'loudest 0.1 s stretches',[(round(v,2),a) for v,a in sorted(q)[::-1][:5]],flush=True)
    for nm,sel in (('H1',[0]),('L1',[1])):
        fn=f'{D}/diag/{n}_{nm}.npz'
        if not os.path.exists(fn): analyse([d[i] for i in sel],float(b[0]),fn,np.random.default_rng(5),t0s=[float(b[3+i]) for i in sel],label=n+' '+nm+' only')
    fn=f'{D}/diag/{n}_E.npz'
    if not os.path.exists(fn): analyse(d,float(b[0]),fn,np.random.default_rng(6),tab=dict(np.load(D+'/table_E.npz')),label=n+' SEOBNRv4 table')
