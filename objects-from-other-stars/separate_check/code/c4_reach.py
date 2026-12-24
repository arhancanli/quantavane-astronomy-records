"""Fourth check, program B. Reach for interstellar objects from the chances of program A (known asteroids, last-seen dates), tied to new finds by ONE number f.
argv: the folder of this release. Uses the simulated object-days of third_program/data (read only)."""
import sys,re,json,numpy as np; from scipy.optimize import brentq; B=sys.argv[1]; W=B+'/third_program/data/'; sys.path.insert(0,B+'/separate_check/code'); import c4_recur as R
nv,no,ne,nd=R.nv,R.no,R.ne,R.nd; z=np.load(B+'/separate_check/data/recur.npz'); a,g,d,T,n1=z['a'],z['g'],z['d'],z['T'],z['n']
# smooth version: chance = function of brightness only after a trail loss, for cells without asteroids
vm=(np.r_[16.5,R.VB[1:-1]]+R.VB[1:])/2; om=np.sqrt(np.maximum(R.OB[:-1],.12)*R.OB[1:]); x=om*30/3/24; tr=1.25*np.log10(1+.67*x*x/(1+1.16*x)); Ve=(vm[:,None]+tr[None,:]).ravel(); lo=np.array([17,18,18.5,19,19.5,20,20.5,21,21.5,22,22.5]); b=np.clip(np.searchsorted(lo,Ve),0,11); ev=np.bincount(b,n1,12); exs=np.bincount(b,T*np.average(g,weights=[0,1,1,1,2,4])*0+T,12); h=np.zeros(12)
Tw=(n1/np.maximum(a,1e-9)); Tw[n1==0]=T[n1==0]*.3; h=np.bincount(b,n1,12)/np.maximum(np.bincount(b,Tw,12),1e-9)   # Tw = exposure weighted with elongation and declination
sm=np.where(np.arange(12)<11,h,.0)[b]; sm[Ve>22.5]=h[10]*np.exp(-(Ve[Ve>22.5]-22.25)/.35); a2=np.where(n1>=5,a,sm); print('trail loss by speed bin',np.round(tr,2)); print('smooth chance a day by corrected brightness',[(float(l),round(float(v),4)) for l,v in zip(lo,h)])
sp=lambda C:(C//(ne*nd),C//nd%ne,C%nd); hz=lambda C,A:(lambda s:A[s[0]]*g[s[1]]*d[s[2]])(sp(C))
def surv(J,D,x):
    o=np.lexsort((D,J)); y=x[o]; cs=np.cumsum(y); j=J[o]; first=np.r_[True,j[1:]!=j[:-1]]; base=np.maximum.accumulate(np.where(first,cs-y,-1)); p=np.exp(-(cs-y-base))*(1-np.exp(-y)); out=np.empty_like(p); out[o]=p; return out
NEA={}
for l in (19,20,21,22,23,24): u=np.load(B+'/separate_check/data/ln_%g.npz'%l); NEA[l]={k:u[k] for k in ('J','D','C','pop','m','fast','w25','act','actf','mb')}
YR=(np.datetime64('2026-12-20')-np.datetime64('2025-01-01')).astype(int)/365.25
def nea(A,f,pasty=True):
    r={}
    for l,v in NEA.items():
        J,D=v['J'].astype(int),v['D'].astype(int); w=v['w25']; 
        if l<22:
            q=np.load(W+'h_%g.npz'%l); y=np.zeros(int(v['m'])); np.add.at(y,q['J'].astype(int),5*hz(q['C'].astype(int),A)); unk=w.mean(); fn=lambda s:np.exp(-s*y).mean()-unk; s=brentq(fn,1e-6,500) if fn(500)<0 else 500; w=np.exp(-s*y)
        p=surv(J,D,f*hz(v['C'].astype(int),A))*w[J]*v['pop']/v['m']; r[l]=(p.sum(),(p*v['fast'][J]).sum(),float(v['act']),float(v['actf']))
    return r
for nm,A in (('cells',a),('smooth where empty',a2)):
    for f in (1.,.7,.5,.3): r=nea(A,f); print('new asteroids a year, calculated/real,',nm,'f=%.1f'%f,{l:'all %.0f/%.0f=%.2f fast %.0f/%.0f=%.2f'%(x[0],x[2],x[0]/x[2],x[1],x[3],x[1]/x[3]) for l,x in r.items()})
F={}
for lab,i,j in (('all',0,2),('fast',1,3)):
    F[lab]=np.exp(brentq(lambda t:sum(nea(a2,np.exp(t))[l][i] for l in (19,20,21))-sum(float(NEA[l][['act','','actf'][j-2] if j==2 else 'actf']) for l in (19,20,21)),-5,3)); print('f that gives the real finds at H 19 to 22,',lab,'%.2f'%F[lab])
HI=[12,14,16,17,18,19,20,21,22.1,23,24,25]; POST=8.92; LANE=dict(zip(HI,json.load(open(W+'final.json'))['main']['R'])); out={}
for nm,A,f,mbx in (('f=1 (every detection of a new object is followed up)',a2,1.,0),('f from all asteroids',a2,F['all'],0),('f from fast asteroids',a2,F['fast'],0),('f from all, days with belt-like motion do not count',a2,F['all'],1),('f=1, belt-like days do not count',a2,1.,1)):
    r=[]
    for H in HI:
        q=np.load(W+'i_%g.npz'%H); J=q['J'].astype(int); x=f*float(q['st'])*hz(q['C'].astype(int),A)
        if mbx: x=x*~np.load(B+'/separate_check/data/li_%g.npz'%H)['mb']
        t=np.zeros(int(q['n'])); np.add.at(t,J,x); r.append(float(q['w'])*(1-np.exp(-t)).sum()*POST)
    out[nm]=r; print('REACH since 1I |',nm,{h:float('%.3g'%v) for h,v in zip(HI,r)}); print('   over lane',[round(v/LANE[h],2) for h,v in zip(HI,r)])
json.dump(dict(HI=HI,F=F,reach=out),open(B+'/separate_check/data/reach_recur.json','w')); print('RESULT reach done')
