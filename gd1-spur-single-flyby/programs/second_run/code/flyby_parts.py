"""Parts of the flyby family (recent and older flybys, ranges printed in 2019), from the full weights of the eight runs. Writes tables/flyby_parts.csv. Made after the second reading of the paper: not part of RULE2."""
import sys,os,csv; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np; from dl_common import H; from fam2_read import wq,chance
out=[]; ess=lambda w: w.sum()**2/(w**2).sum() if w.sum()>0 else 0
for g in('log19','modern'):
    D=[]
    for s in '1234':
        q=np.load(H+f'/data/fam2_{g}_{s}.npz'); W=q['W']/q['W'].sum(); O=q['O'].astype(float); D.append((q['X'],O,W,ess(W),chance(O)>.0027))
    cond={'all':lambda X,O:np.ones(len(X),bool),'younger than 0.25 Gyr':lambda X,O:X[:,0]<.25,'older than 0.25 Gyr':lambda X,O:X[:,0]>=.25,'inside the ranges of 2019':lambda X,O:(np.hypot(X[:,1],X[:,2])<50)&(X[:,5]<8)&(X[:,6]<np.log10(20)),'younger and outside the ranges of 2019':lambda X,O:(X[:,0]<.25)&~((np.hypot(X[:,1],X[:,2])<50)&(X[:,5]<8)&(X[:,6]<np.log10(20))),'500 pc or more behind':lambda X,O:O[:,10]>=.5,'500 pc or more behind, younger':lambda X,O:(O[:,10]>=.5)&(X[:,0]<.25)}
    for n,f in cond.items():
        for v in('any','below 1 km/s'):
            K=[f(X,O)&((np.abs(O[:,19])<1) if v!='any' else True) for X,O,_,_,_ in D]; w=np.concatenate([d[2]*d[3]*k for d,k in zip(D,K)]); tot=sum(d[3] for d in D); A=np.concatenate([d[4] for d in D]); O=np.concatenate([d[1] for d in D]); X=np.concatenate([d[0] for d in D]); r=[d[2][k&d[4]].sum()/d[2][k].sum() if d[2][k].sum()>0 else np.nan for d,k in zip(D,K)]
            if w.sum()==0: continue
            z=[.16,.5,.84]; out.append([g,n,v,'%.4f'%(w.sum()/tot),'%.0f'%ess(w),'%.5f'%(w[A].sum()/w.sum()),'%.5f'%np.nanmin(r),'%.5f'%np.nanmax(r),*['%.3f'%x for x in wq(O[:,5],w,z)],*['%.0f'%(1e3*x) for x in wq(O[:,10],w,z)],*['%.3f'%x for x in wq(O[:,18],w,z)],'%.2f'%wq(X[:,5],w,[.5])[0],'%.0f'%wq(np.hypot(X[:,1],X[:,2]),w,[.5])[0],*['%.0f'%(1e3*x) for x in (wq(O[A,10],w[A],[.025,.975]) if w[A].sum()>0 else [np.nan]*2)]])
P=H+'/../../tables/flyby_parts.csv'
with open(P,'w',newline='') as f: c=csv.writer(f); c.writerow('galaxy part radial_velocity_offset share_of_weight effective share_agree share_agree_lowest_run share_agree_highest_run along16 along50 along84 dist16 dist50 dist84 across30_16 across30_50 across30_84 log_mass50 closest50 agree_dist2.5 agree_dist97.5'.split()); c.writerows(out)
for r in out: print(' | '.join(r[:3])+' ::',' '.join(r[3:]))
print('RESULT parts',len(out))
