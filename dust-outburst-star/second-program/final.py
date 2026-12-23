import warnings; warnings.filterwarnings('ignore'); import sys; sys.path.insert(0,'./code')
import numpy as np,pandas as pd,json,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import brentq
from wise_ana import load,stats
S='scratch/coll2/'; H='./'
D={b:load(b) for b in (1,2)}; g=pd.read_csv(H+'data/gaia_stats.csv'); x1=pd.read_csv(H+'data/spherex_visits.csv'); x=pd.read_csv(H+'data/spherex_joint.csv'); x=x.merge(x1[['star','win','y1','y2','y3']],on=['star','win'],how='left')
hy=[]
for k in range(12):
    for v in range(24): hy.append(dict(star='S%02d'%(k+1),year=round(D[1]['yr'][v],3),W1_mJy=D[1]['F'][k,v],W1_err=D[1]['E'][k,v],W2_mJy=D[2]['F'][k,v],W2_err=D[2]['E'][k,v],n_exp_W1=D[1]['nf'][k,v],n_exp_W2=D[2]['nf'][k,v]))
pd.DataFrame(hy).round(4).to_csv(H+'wise_halfyear.csv',index=False)
rows=[]
for k in range(12):
    lab='S%02d'%(k+1); r=dict(star=lab); ir=False; hint=False
    for b in (1,2):
        d=D[b]; s=stats(d,k); c=[stats(d,i) for i in d['good']]; cc=np.array([max(q['zmax'],abs(q['step'])) for q in c]); me=max(s['zmax'],abs(s['step'])); pct=(cc<me).mean(); t1=abs(s['step'])>5 or max(s['nup'],s['ndn'])>=2; t2=max(abs(s['dstep']),s['amp']/2)>0.10; ok=t1 and t2 and pct>=0.95; ir|=ok; hint|=(not ok and me>5 and pct>=0.95)
        r.update({'W%d_2010_mJy'%b:s['f2010'],'W%d_2010_err'%b:s['e2010'],'W%d_2023_24_mJy'%b:s['f2023'],'W%d_2023_24_err'%b:s['e2023'],'W%d_step_sigma'%b:s['step'],'W%d_max_mJy'%b:np.nanmax(d['F'][k]),'W%d_max_dev_sigma'%b:s['zmax'],'W%d_pct_of_comparison'%b:pct})
    q=g[g.label==lab].iloc[0]; vis=(q.slow_sig>5 and q.slow>0.02) or (q.ndip>=3 and q.dipdays>=2 and q.scat*5<1) 
    r.update(IR_3to5um='CHANGED' if ir else 'hint' if hint else 'no change',gaia_source_id=int(q.source_id),G=q.G,G_transits=int(q.n),G_scatter=q.scat,G_halfyear_range=q.slow,G_dips=int(q.ndip),G_dip_days=int(q.dipdays),G_deepest=q.deep,visible='CHANGED' if vis else 'no change')
    for w,nm in (('3.0-3.8','SPX_3.0_3.8'),('4.0-5.0','SPX_4.0_5.0')):
        z=x[(x.star==lab)&(x.win==w)].iloc[0]
        for i,h in enumerate(('2025b','2026a','2026b')): r['%s_%s_mJy'%(nm,h)]=z['f%d'%(i+1)]; r['%s_%s_err'%(nm,h)]=z['e%d'%(i+1)]
        r[nm+'_2025b_to_2026b_sigma']=z.z13; y=x1[(x1.star==lab)&(x1.win==w)].iloc[0]; r[nm+'_2025b_to_2026b_sigma_first_version']=y.z13
        for i,h in enumerate(('2025b','2026a','2026b')): r['%s_%s_mJy_first_version'%(nm,h)]=y['f%d'%(i+1)]
    rows.append(r)
R=pd.DataFrame(rows); R.round(4).to_csv(H+'result.csv',index=False); print(R[['star','IR_3to5um','visible','W1_step_sigma','W2_step_sigma','G_dips']].to_string())
# ---- changed stars: seasonal beam term removed, excess, colour temperature, figure
def pl(l,T): return 1/l**3/(np.exp(14387.77/l/T)-1)
ep=json.load(open(H+'data/gaia_epoch.json'))
for k in [i for i in range(12) if rows[i]['IR_3to5um']=='CHANGED' or rows[i]['visible']=='CHANGED']:
    lab='S%02d'%(k+1); out={}; yr=D[1]['yr']; q0=yr<2019.2
    for b in (1,2):
        F,E=D[b]['F'][k].copy(),D[b]['E'][k]; m=np.average(F[q0],weights=E[q0]**-2)
        for t in (0,1): j=(np.arange(24)%2==t); F[j]-=np.average(F[j&q0],weights=E[j&q0]**-2)-m
        out[b]=(F,E,m,F-m)
    q=[e for e in ep if e['label']==lab and e['g_flux']]; t=2010+np.array([float(e['g_obs_time']) for e in q])/365.25; f=np.array([float(e['g_flux']) for e in q]); f/=np.median(f)
    ff,a=plt.subplots(3,1,figsize=(10,10),sharex=True); a[0].plot(t,f,'k.',ms=4,label='G'); 
    for c,cl in (('bp_flux','tab:blue'),('rp_flux','tab:red')): v=np.array([float(e[c]) if e[c] else np.nan for e in q]); a[0].plot(t,v/np.nanmedian(v),'.',c=cl,ms=3,alpha=.5,label=c[:2].upper())
    a[0].set_ylabel('visible / median'); a[0].legend(); a[0].set_title(lab+' (blind label): Gaia DR4, WISE/NEOWISE single exposures, SPHEREx')
    for b,cl,w in ((1,'tab:blue','3.0-3.8'),(2,'tab:red','4.0-5.0')):
        a[1].errorbar(yr,out[b][0],out[b][1],fmt='o',c=cl,ms=4,label='W%d %.1f um'%(b,(3.4,4.6)[b-1])); z=x[(x.star==lab)&(x.win==w)].iloc[0]; a[1].errorbar([z.y1,z.y2,z.y3],[z.f1,z.f2,z.f3],[z.e1,z.e2,z.e3],fmt='s',mfc='w',c=cl,label='SPHEREx %s um, joint fit'%w); y=x1[(x1.star==lab)&(x1.win==w)].iloc[0]; a[1].errorbar([y.y1,y.y2,y.y3],[y.f1,y.f2,y.f3],[y.e1,y.e2,y.e3],fmt='^',mfc='w',c=cl,alpha=.5,label='SPHEREx %s um, neighbours fixed at WISE'%w); a[1].axhline(out[b][2],c=cl,lw=.5,ls=':')
    a[1].set_ylabel('flux, mJy'); a[1].legend(fontsize=8); r=out[1][3]/out[2][3]; er=np.abs(r)*np.hypot(out[1][1]/out[1][3],out[2][1]/out[2][3]); T=[]
    for v in range(24):
        if yr[v]<2019.3: continue
        tt=[brentq(lambda T:pl(3.3526,T)/pl(4.6028,T)-min(max(u,.03),1.6),150,6000) for u in (r[v],r[v]-er[v],r[v]+er[v])]; T.append((yr[v],*tt))
    T=np.array(T); a[2].errorbar(T[:,0],T[:,1],[T[:,1]-T[:,2],T[:,3]-T[:,1]],fmt='ko'); a[2].set_ylabel('colour temperature of\nthe extra light, K'); a[2].set_xlabel('year'); plt.tight_layout(); plt.savefig(H+'fig_%s.png'%lab,dpi=80)
    print(lab,'quiet W1 %.2f W2 %.2f mJy'%(out[1][2],out[2][2])); print(' '.join('%.2f:%.2f/%.2f'%(yr[v],out[1][3][v],out[2][3][v]) for v in range(24))); print('T',' '.join('%.1f:%d'%(p[0],p[1]) for p in T))
