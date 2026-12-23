"""Control 1b: absolute ln Z of the baseline model and best chi2 against table 2 of 2609.05264 (TOI-270 d only before the freeze)."""
import os as _os; ROOT=_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))+'/'
import sys; sys.path.insert(0,ROOT+'A')
import numpy as np, life_core as L
PUB={'TOI-270d':dict(JExoRES=(199.31,34.2),JexoPipe=(187.45,50.0)),'K2-18b':dict(JExoRES=(213.08,29.1),JexoPipe=(207.97,29.2)),'TOI-732c':dict(JExoRES=(208.61,37.9),JexoPipe=(199.97,47.6))}
for pl in sys.argv[1].split(','):
    for tag,kw in [('std',{}),('P .001',dict(pl=.001)),('P .1',dict(pl=.1)),('N=32768',dict(N=32768)),('seed 5',dict(seed=5)),('CIA x10',dict(cf=10)),('CIA/10',dict(cf=.1))]:
        L.CIAF=kw.pop('cf',1.) if 'cf' in kw else 1.
        L.PLINE=kw.pop('pl',.01)
        P=L.Planet(pl,**kw); b=P.depth(); o=[]
        for s in PUB[pl]:
            d=L.load(pl,s); p=L.pre(b,d[:,3]); c=-.5*np.log(2*np.pi*(d[:,3]*1e-6)**2).sum(); z=L.lnZ(d[None,:,2],p)[0]+c
            y=d[:,2]; w=p['w']; db=(y*w).sum()/p['W']; x2=((y-db)**2*w).sum()+p['q']-2*p['c']@(y-db); lo=p['mb']-13.8*p['sl']; hi=p['mb']+2.3*p['sl']; ok=(db>lo)&(db<hi)&p['ok']; o.append('%s lnZ %.2f (pub %.2f) chi2min %.1f (pub %.1f)'%(s,z,PUB[pl][s][0],x2[ok].min(),PUB[pl][s][1]))
        print(pl,tag,' | '.join(o))
