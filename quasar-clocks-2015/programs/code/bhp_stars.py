"""C4: long-period stars, ASAS-SN period and epoch (data 2013-2018) tested on ZTF r after MJD 58868; and PKS 2131-021 outside its fit window."""
import sys,json,os,numpy as np; sys.path.insert(0,'code'); import bhp_core as c, bhp_new as nw
S=json.load(open('data/targets.json')); M=json.load(open('data/miras_sel.json')); off=[]
for i,m in enumerate(M):
    s=S.get('M%02d'%i); d=nw.load(None,['',s['oid'][1]],'Z') if s else None
    if d is None or (d[0]>58868).sum()<12: print('M%02d'%i,'no ZTF curve'); continue
    t,y,e,k,g=d; tm=m['E']; tm=tm-2400000.5 if tm>2400000 else (tm-.5+50000 if tm<50000 else tm); q=t>58868; x=2*np.pi*(t[q]-tm)/m['P']; H=np.c_[np.ones(q.sum()),-np.cos(x),-np.sin(x)]; p=np.linalg.lstsq(H,y[q],rcond=None)[0]; r=1-((y[q]-H@p)**2).sum()/((y[q]-y[q].mean())**2).sum()
    o=np.arctan2(p[2],p[1])/(2*np.pi); off.append(o); print('M%02d P %.1f d  V amp %.1f  ZTF r half amplitude %.2f  phase off %.3f cycle  explained %.2f  n %d'%(i,m['P'],m['Amp'],np.hypot(p[1],p[2]),o,r,q.sum()))
off=np.array(off); print('RESULT C4: %d stars, within 0.15 cycle: %d, median %.3f'%(len(off),(abs(off)<.15).sum(),np.median(off)))
d=nw.load(S['PKS2131']['gid'],S['PKS2131']['oid'])
if d is not None:
    t,y,e,k,g=d; P,tm,A=1764.,59786.,.36; q=(t<58194)|(t>60196); T,Y,Ee,K,Gg=t[q],y[q],e[q],k[q],g[q]; n=c.fitnoise(t,y,e,k,g,1.283)
    for nm,m in (('Gaia before 2018.2',T<58194),('ZTF after 2023 Sep 9',T>60196),('both',T>0)):
        if m.sum()<8: print('PKS',nm,'only',m.sum(),'bins'); continue
        L=c.chol(T[m],Ee[m],Gg[m],n); x=2*np.pi*(T[m]-tm)/P; kk=K[m]+100*(T[m]>59000) ; p,C,_,_=c.gls(L,np.c_[c.offs(kk if nm=='both' else K[m]),-np.cos(x),-np.sin(x)],Y[m]); a,b=p[-2:]; print('PKS 2131-021',nm,'bins',m.sum(),'in phase a/A %.2f +- %.2f, quarter off b/A %.2f +- %.2f'%(a/A,C[-2,-2]**.5/A,b/A,C[-1,-1]**.5/A),'noise s %.2f tau %.0f'%(n[0],n[1]))
