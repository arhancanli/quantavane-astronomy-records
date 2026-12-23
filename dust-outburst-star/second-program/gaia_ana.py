import json,numpy as np,pandas as pd,sys
H='./'
r=pd.DataFrame(json.load(open(H+'data/gaia_epoch.json'))); mad=lambda x:1.4826*np.median(np.abs(x-np.median(x)))
print(len(r),r.label.value_counts().to_dict() if len(r.label.unique())<20 else ''); print(r.iloc[0].to_dict())
num=lambda c:pd.to_numeric(r[c],errors='coerce'); 
for c in ('g_obs_time','g_flux','g_flux_error','g_mag','bp_flux','bp_flux_error','rp_flux','rp_flux_error','bp_obs_time','rp_obs_time'): r[c]=num(c)
r['yr']=2010+r.g_obs_time/365.25 if r.g_obs_time.median()<1e5 else r.g_obs_time
r['pf']=r.transit_proc_flags.astype(str); r['af']=r.transit_acq_flags.astype(str); print('time',r.yr.min(),r.yr.max(),'proc flags',r.pf.value_counts().head(6).to_dict(),'acq',r.af.value_counts().head(5).to_dict())
rows=[]
for sid,g in r.groupby('source_id'):
    lab=g.label.iloc[0]; g=g[np.isfinite(g.g_flux)&(g.g_flux>0)].sort_values('yr')
    if len(g)<10: rows.append(dict(label=lab,source_id=sid,n=len(g))); continue
    f=g.g_flux.values; m=np.median(f); s=mad(f)/m; y=g.yr.values; hy=np.floor((y-2014.5)*2); d=[(np.median(f[hy==h]),max(mad(f[hy==h]),0.5*np.median(g.g_flux_error.values[hy==h]))/np.sqrt((hy==h).sum())*1.25,h) for h in np.unique(hy) if (hy==h).sum()>=3]; d=np.array(d); i,j=d[:,0].argmin(),d[:,0].argmax()
    dip=(f<m*(1-max(5*s,0.05))); slow=(d[j,0]-d[i,0]); o=dict(label=lab,source_id=sid,n=len(g),G=np.median(g.g_mag),scat=s,med_err=np.median(g.g_flux_error/f),slow=slow/m,slow_sig=slow/np.hypot(d[i,1],d[j,1]),ndip=int(dip.sum()),dipdays=len(np.unique(np.round(y[dip]*365.25))),deep=1-f.min()/m,up=f.max()/m-1)
    for b in ('bp','rp'):
        v=g[b+'_flux'].values; k=np.isfinite(v)&(v>0); o[b+'_scat']=mad(v[k])/np.median(v[k]) if k.sum()>5 else np.nan; o[b+'_corr']=np.corrcoef(f[k],v[k])[0,1] if k.sum()>5 else np.nan
    rows.append(o)
t=pd.DataFrame(rows).sort_values(['label','source_id']); t.to_csv(H+'data/gaia_stats.csv',index=False); c=t[t.label=='comp']; print('comparison stars',len(c),'scatter 50/90/max',c.scat.quantile([.5,.9,1]).round(4).tolist(),'slow 50/90/max',c.slow.quantile([.5,.9,1]).round(4).tolist(),'ndip>=3:',int((c.ndip>=3).sum()),'slow_sig',c.slow_sig.quantile([.5,.9,1]).round(1).tolist()); print(t[t.label!='comp'].drop(columns='source_id').round(4).to_string(index=False))
