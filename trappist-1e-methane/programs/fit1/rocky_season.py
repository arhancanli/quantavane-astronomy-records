"""Strongest doubt, looked at after the first result: spots live for months, so visits of one season are not independent. Amplitude per visit and per season; error from the scatter of the 7 seasons (jackknife)."""
import sys,os,json; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, rocky_joint as RJ, rocky_tmpl as TT
nm,t,wl=TT.grid(250); nm=[tuple(q) for q in nm]; B=RJ.basis3(nm,t); SE={'2023 Jun-Jul':['01331001','01331002','01331003','01331104'][:0],}
S=[('2023 Jun-Jul',['01331001','01331003','01331104']),('2023 Oct',['01331002']),('2024 Jul',['06456001','06456003']),('2024 Dec',['06456015']),('2025 Jun-Jul',['06456004','06456005','06456002','09256006','09256008','09256009']),('2025 Oct-Dec',['09256007','09256010','09256011','12492001','09256012']),('2026 Jun',['09256013'])]
Q=[('CO2',.01,1.),('CO2',4e-4,1.),('CO2',.01,.1),('CO2',1.,1.),('CO2',1.,.01),('CH4',.06,1.5),('CH4',.06,.01),('CH4',1e-3,1.),('CH4',1e-3,.1),('H2O',1e-3,1.)]; out={}
for f in ('fit_10','fit_local'):
    R=dict(np.load(f'data/{f}.npz')); j=RJ.J(R,'joint'); q=j.hyper(np.array([j.tv(b) for b in B]).T); G=RJ.J(R,'joint'); G.q=j.q
    for n in Q:
        T=[t[nm.index(n)]]; a=[];s=[]
        for _,vs in S:
            k=RJ.J(R,'joint',vs); k.c=RJ.cho_factor(k.cov(j.q),lower=True); k.Ky=RJ.cho_solve(k.c,k.y); x,e,_=k.amp(T); a.append(x[0]); s.append(e[0])
        a,s=np.array(a),np.array(s); w=1/s**2; m=(a*w).sum()/w.sum(); chi=(((a-m)/s)**2).sum(); jk=np.array([(np.delete(a*w,i)).sum()/np.delete(w,i).sum() for i in range(7)]); sj=np.sqrt(6/7*((jk-jk.mean())**2).sum()); s0=w.sum()**-.5; tau2=max(0,(chi-6)/(w.sum()-(w**2).sum()/w.sum())); w2=1/(s**2+tau2); m2=(a*w2).sum()/w2.sum(); s2=w2.sum()**-.5
        out[f+'|%s %g %g'%n]=dict(a=a.tolist(),s=s.tolist(),m=m,s0=s0,jack=sj,m2=m2,s2=s2); print(f,'%-3s %g %g bar'%n,'seasons',' '.join('%+.2f'%x for x in a),'| chi2 %.1f for 6 | mean %+.2f+-%.2f, with season scatter %+.2f+-%.2f: excluded %.1f seen %.1f, jackknife %.2f'%(chi,m,s0,m2,s2,(1-m2)/s2,m2/s2,sj))
json.dump(out,open('data/season.json','w')); print('RESULT season')
