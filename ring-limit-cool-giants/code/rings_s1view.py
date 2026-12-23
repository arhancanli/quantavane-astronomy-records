import json,glob,numpy as np,pandas as pd,sys
D=pd.DataFrame([json.load(open(f)) for f in glob.glob(__import__('os').environ.get('S1','data/s1')+'/*.json')]); D=D[D.n>0]; D['kk']=[np.exp(p[0]) for p in D.p]/D.k0; D['b']=[p[1] for p in D.p]; D['lr']=[p[2] for p in D.p]; D['elr']=[e[2] for e in D.ep]; D['ek']=[e[0] for e in D.ep]; D['cr']=D.chi2/D.N
G=pd.read_csv('data/gaia.csv'); D=D.merge(G[['id','mass_flame','radius_flame','mass_flame_spec','radius_flame_spec','sm','sr']],on='id',how='left'); T=pd.read_csv('data/targets.csv')[['id','ecc','om','T14h','Rs']]; D=D.merge(T,on='id')
D['gp']=np.log(1.41*D.mass_flame/D.radius_flame**3); D['gs']=np.log(1.41*D.mass_flame_spec/D.radius_flame_spec**3); D['gm']=np.nanmean(D[['gp','gs']],axis=1); D['cat']=np.log(1.41*D.sm/D.sr**3)
rob=lambda x: 1.4826*np.nanmedian(abs(x-np.nanmedian(x)))
for k in ('hot','cool'):
    d=D[(D.kind==k)]; print(k,len(d),'k within 5%%: %.2f (S/N>100: %.2f)'%((abs(d.kk-1)<.05).mean(),(abs(d.kk-1)<.05)[d.sn>100].mean()),'median k/k0 %.3f'%d.kk.median(),'median chi2r %.2f'%d.cr.median(),'chi2r>2:',(d.cr>2).sum())
    d=d[(d.elr<.15)&((d.ecc<.05)|(d.ecc.isna())|(k=='cool'))]; sh=0 if k=='hot' else 3*np.log((1+d.ecc.fillna(0)*np.sin(np.radians(d.om.fillna(0))))/np.sqrt(1-d.ecc.fillna(0)**2))
    print('  density n',len(d),{g:(round(float(np.nanmedian(d.lr-sh-d[g])),3),round(float(rob(d.lr-sh-d[g])),3),int((d[g].notna()).sum())) for g in ('gp','gs','gm','cat')})
bad=D[(abs(D.kk-1)>.05)&(D.sn>60)]; print(bad[['id','kind','src','n','sn','kk','ek','b','cr','T14h','T14']].round(3).to_string(index=False)[:3500])
