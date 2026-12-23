"""The stars my search finds in the real sample: hostile tests. Printed: known neighbours, telescope offset, scan model, halves, acceleration, and the same star with a telescope offset that changes in time (straight line in each period)."""
import sys; sys.path.insert(0,'.')
import wd2_lim as L,numpy as np,json,pandas as pd
cal=json.load(open(L.O+'lim_calib.json')); T,k=cal['T'],L.kf(cal['k']); W,px=L.wd(); A=pd.read_csv(L.B+'data/sampleA.csv').set_index('GaiaEDR3'); F=pd.read_csv(L.B+'data/sealed_results.csv').set_index('id'); ids=[int(x) for x in sys.argv[1:]]; b0=L.baseM
def b_lin(d,acc):
    t,p,f,w,e,fv=d; X=[b0(d,acc)]; seg=np.digitize(t,L.EV); sg=np.where(fv==0,.5,-.5)
    for q in range(4):
        m=seg==q
        if m.sum()>=10 and min((sg[m]>0).sum(),(sg[m]<0).sum())>=4: X.append(np.where(m,sg*(t-t[m].mean()),0)[:,None])
    return np.hstack(X)
def b_scan(d,acc): return np.hstack([b0(d,acc),np.array([g(h*d[1]) for h in(2,3,4) for g in(np.sin,np.cos)]).T])
for i in ids:
    d=W[i]['d']; r=A.loc[i]; f=F.loc[i]; print('\n%d G %.2f Teff %.0f nu_eff %.2f plx %.1f | first program: gain %.1f P %.0f m %.1f red %.2f'%(i,r.Gmag,r.TeffH,f.nu,r.Plx,f.gain,f.P,f.m,f.red))
    for n,bf in(('own model',b0),('telescope offset straight lines',b_lin),('scan angle terms',b_scan)):
        L.baseM=bf; s=L.St(d,k(W[i]['g'])); z=s.run(s.y,px[i],T); print('  %-32s gain %.1f P %.0f m %.1f a0 %.3f e %.2f red %.2f acc %d'%(n,z['gain'][0],z['P'][0],z['m'][0],z['a0'][0],z['e'][0],z['red'][0],z['acc'][0]))
    L.baseM=b0
