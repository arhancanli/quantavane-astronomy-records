import os,sys,json; C2=os.path.dirname(os.path.abspath(__file__))+'/'; sys.dont_write_bytecode=True; sys.path[:0]=[C2,C2+'../code/']; os.chdir(C2+'..')
import numpy as np, ry3_run as R, ry3_fit as F, rocky_second as S2
CM=json.load(open(C2+'compare.json')); sp,er=CM['spec'],CM['err']; w=R.WL; fb=S2.fb; VI=F.VIS
print('program 2 has no e for',[v for v in VI if S2.colour(v,4) is None]); 
def amp(y,s,t): X=np.c_[t,np.ones(35),np.log(w)]; C=np.linalg.inv((X/s[:,None]**2).T@X); return (C@((X/s[:,None]**2).T@y))[0],C[0,0]**.5
A3=json.load(open(C2+'third.json'))
for n in (R.CH,R.CO,R.COs,('CH4',1e-3,1.)):
    T=R.TT[n]; ar={}
    for t in ('P1','P2','P3'):
        k=[v for v in VI if f'{v}|4' in sp[t] and f'{v}|4' in sp['P2']]; Y=np.array([sp[t][f'{v}|4'] for v in k]); s=np.array([er[t][f'{v}|4'] for v in k]); m=(Y/s**2).sum(0)/(1/s**2).sum(0); ar[t]=np.array([amp(y-m,q,T)[0] for y,q in zip(Y,s)])
    fl=np.array([v!='06456001' for v in k]); print(n,'measure of the lane (its rocky_diag): '+'; '.join('%s-%s all %.2f, without 6456-001 %.2f'%(a,b,np.corrcoef(ar[a],ar[b])[0,1],np.corrcoef(ar[a][fl],ar[b][fl])[0,1]) for a,b in (('P1','P2'),('P1','P3'),('P2','P3'))))
    for t in ('P1','P2','P3'):
        for skip in ((),('06456001',)):
            k=[v for v in VI if f'{v}|4' in sp[t] and f'{v}|1' in sp[t] and v not in skip]; a=[];s=[]
            for v in k: x=amp(np.array(sp[t][f'{v}|4'])-fb*np.array(sp[t][f'{v}|1']),np.hypot(er[t][f'{v}|4'],fb*np.array(er[t][f'{v}|1'])),T); a.append(x[0]); s.append(x[1])
            m=R.re_mean(np.array(a),np.diag(np.array(s)**2)); print('   pairs e-b, weights of program 2,',t,'without 6456-001' if skip else 'all','n',len(k),'%+.2f+-%.2f excluded %.1f seen %.1f'%(m[0],m[1],m[4],m[3]))
print('RESULT small2')
