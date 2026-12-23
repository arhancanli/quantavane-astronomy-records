"""Recomputes every joint value of the paper from the files in data/ (numpy, scipy; a few seconds). Writes data/results.json.
first_program.npz : ln likelihood on the plane y = ln(area after / area before) (61 values, -1.5 to 1.5) x final spin (33 values, 0 to 0.98), one plane per event and setting; sim_G, sim_B0, sim_B1: 6 simulated signals per event
second_program.npz: the same with 50 spins; names START_PRIOR_EVENT (START 5, 7, 10, 13; PRIOR gauss, loud, amp1, amp) and wSECONDS_AREAS_EVENT (0.1 or 0.4 s of data; area before from the second (own) or the first program)
The calibration with 400 signals per event is made by code/second/calibrate.py from the strain; its results are in runs.json and calibration.csv
usage: python joint.py"""
import os,json,numpy as np
from scipy.stats import norm
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/'; Y=np.arange(-30,31)*.05
N9='GW250331_013448 GW250813_021200 GW251116_232221 GW250727_180329 GW251105_125919 GW250904_102208 GW251117_213833 GW250727_200148 GW250904_033307'.split(); NM='GW250827_012757 GW250904_134952 GW250712_142532 GW250204_055259'.split()
sig=lambda p: float(norm.isf(np.clip(p,1e-300,1)))
def summ(L):
    """5, 50, 95 per cent points of y (flat prior in y) and the share below zero"""
    p=np.exp(L-L.max()); p[[0,-1]]*=.5; c=np.r_[0,np.cumsum((p[1:]+p[:-1])/2)]; c/=c[-1]; return np.interp([.05,.5,.95],c,Y),float(np.interp(0,Y,c))
def over_spin(J): m=J.max((-2,-1),keepdims=True); return np.log(np.exp(J-m).mean(-1)+1e-300)+m[...,0]
def zL(J): return np.sqrt(np.maximum(0,2*(J.max((-2,-1))-J[...,Y<=1e-9,:].max((-2,-1)))))     # best ending anywhere against the best ending without growth
def value(J): J=np.asarray(J,float); q,p=summ(over_spin(J)); return dict(y=q.tolist(),p=p,zB=sig(p),zL=float(zL(J)))
def groups(A,N,seed=1,boot=None):
    """simulated groups: one of the simulated signals of each event; rows y05, y50, y95, share below zero, z_L"""
    r=np.random.default_rng(seed); A=[a[boot.integers(0,len(a),len(a))] for a in A] if boot is not None else A; J=np.zeros((N,)+A[0].shape[1:],np.float32)
    for a in A: J+=a[r.integers(0,len(a),N)].astype(np.float32)
    z=zL(J) if J.ndim==3 else np.zeros(N); L=over_spin(J.astype(float)) if J.ndim==3 else J; return np.array([[*q,p,v] for (q,p),v in zip(map(summ,L),z)])
def first():
    F=np.load(R+'data/first_program.npz'); o={}; g={t:groups(F[f'sim_{t}'],1500) for t in ('G','B0','B1')}; k=np.sqrt(6/5); tr=float(F['sim_true_G'].mean())
    for v in ('main','start5','start7','start13','cut_at_peak','random_spins','lvk_like','flat_quadratures'): o[v]=value(sum(F[f'{v}_{n}'].astype(float) for n in N9))
    z=o['main']['zL']; o['calibrated']={t:dict(from_mean_and_scatter=float((z-g[t][:,4].mean())/(g[t][:,4].std()*np.sqrt(1.15))),share_as_high=float(np.mean(g[t][:,4]>=z)),zL=[float(g[t][:,4].mean()),float(g[t][:,4].std())],zB_above_164=float(np.mean(g[t][:,3]<=norm.sf(1.645))),share_zB_as_high=float(np.mean(g[t][:,3]<=o['main']['p']))) for t in ('B0','B1')}
    b=np.random.default_rng(7); bs=float(np.std([groups(F['sim_G'],300,int(b.integers(1e9)),b)[:,1].mean() for _ in range(40)])); lean=float(g['G'][:,1].mean()-tr); er=float(np.hypot(g['G'][:,1].std()*k,bs)); y=o['main']['y'][1]; o['corrected']=dict(lean=lean,error=er,y=[y-lean-er,y-lean,y-lean+er]); o['relativity_as_low']=float(np.mean(g['G'][:,1]<=y))
    old=summ(sum(F[f'free_{n}'] for n in N9)); w={t:groups(F[f'simfree_{t}'],4000) for t in ('B0','B1')}; o['original_rule']=dict(y=old[0].tolist(),zB=sig(old[1]),zC={t:float((old[0][1]-w[t][:,1].mean())/(w[t][:,1].std()*k)) for t in w}); o['original_rule']['headline']=min(o['original_rule']['zB'],*o['original_rule']['zC'].values())
    o['without']={n:value(sum(F[f'main_{m}'].astype(float) for m in N9 if m!=n)) for n in N9}; o['with near misses']=value(sum(F[f'main_{n}'].astype(float) for n in N9+NM)); o['without the two odd ones']=value(sum(F[f'main_{n}'].astype(float) for n in N9 if n not in (N9[0],N9[3])))
    o['single']={n:(lambda s:dict(y=s[0].tolist(),p=s[1]))(summ(F[f'free_{n}'])) for n in N9+NM+['GW250114_082203','GW150914']}; s=summ(over_spin(F['random_spins_GW250114_082203'].astype(float))); o['GW250114 share, random spins']=sig(s[1]); o['true_y']=tr; return o
def more():
    """typical evidence from 9, 18, 36 events like ours if relativity holds; rough, only 6 simulated signals per event"""
    F=np.load(R+'data/first_program.npz'); o={}
    for k in (1,2,4): g={t:np.concatenate([zL(sum(F[f'sim_{t}'][i][r.integers(0,6,1500)] for i in range(9) for _ in range(k))) for r in [np.random.default_rng([k,3])]]) for t in ('G','B0')}; m=float(np.median(g['G'])); o[str(9*k)]=dict(zL_relativity=m,from_mean_and_scatter=float((m-g['B0'].mean())/(g['B0'].std()*np.sqrt(1.15))),share=float(np.mean(g['B0']>=m)))
    return o
def second():
    S=np.load(R+'data/second_program.npz'); o={}
    for x in (10,5,7,13):
        for k in ('gauss','loud','amp1','amp'): o[f'{x} {k}']=value(sum(S[f'{x}_{k}_{n}'].astype(float) for n in N9))
    for k in ('w0.1_own','w0.1_first','w0.4_own','w0.4_first'): o[k]=value(sum(S[f'{k}_{n}'].astype(float) for n in N9))
    o['without']={n:value(sum(S[f'10_loud_{m}'].astype(float) for m in N9 if m!=n)) for n in N9}; o['single']={n:(lambda s:dict(y=s[0].tolist(),p=s[1]))(summ(over_spin(S[f'10_gauss_{n}'].astype(float)))) for n in N9}; return o
if __name__=='__main__':
    pc=lambda q:'%+.0f%% [%+.0f, %+.0f]'%tuple(100*np.expm1(np.array(q)[[1,0,2]])); a=first(); b=second(); json.dump(dict(first=a,second=b,more=more()),open(R+'data/results.json','w'),indent=1)
    print('first program :',pc(a['main']['y']),'usual count %.2f z_L %.2f'%(a['main']['zB'],a['main']['zL']),'| its own 54 signals: calibrated %.2f'%a['calibrated']['B0']['from_mean_and_scatter'],'| corrected',pc(a['corrected']['y'])); print('second program:',pc(b['10 gauss']['y']),'usual count %.2f z_L %.2f'%(b['10 loud']['zB'],b['10 loud']['zL'])); print('original rule :',pc(a['original_rule']['y']),'usual count %.2f, calibrated %.2f'%(a['original_rule']['zB'],a['original_rule']['headline']))
