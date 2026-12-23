import json,glob,numpy as np,pandas as pd
D=pd.DataFrame([json.load(open(f)) for f in glob.glob(__import__('os').environ.get('S1','data/s1')+'/*.json')]); D=D[D.n>0]; D['k']=[np.exp(p[0]) for p in D.p]; D['b']=[p[1] for p in D.p]; D['cr']=D.chi2/D.N; D['ek']=[e[0] for e in D.ep]
T=pd.read_csv('data/targets.csv')[['id','pl_rade','st_rad','pl_trandep','eR','sr','disc_facility']]; D=D.merge(T,on='id'); D['kp']=.10276*D.pl_rade/11.209/D.st_rad; D['ke']=.10276*D.eR/D.sr; D['kd']=np.sqrt(D.pl_trandep/100)
r=np.c_[D.k/D.kp,D.k/D.ke]; D['best']=np.nanmin(np.abs(r-1),1); D['kd_']=D.k/D.kd-1
for k in ('hot','cool'):
    for lo in (0,100): d=D[(D.kind==k)&(D.sn>lo)]; print(k,'S/N>',lo,len(d),'within 5%% of a published radius ratio: %.2f; within 10%%: %.2f; of sqrt(depth) 5%%: %.2f of %d'%((d.best<.05).mean(),(d.best<.10).mean(),(abs(d.kd_)<.05)[d.kd.notna()].mean(),d.kd.notna().sum()))
d=D[(D.kind=='cool')&(D.best>.05)&(D.sn>100)]; print(d[['id','src','n','sn','k','kp','ke','kd','ek','b','cr']].round(4).to_string(index=False)[:3800])
