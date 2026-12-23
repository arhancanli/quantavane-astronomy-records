import pandas as pd,numpy as np
S='scratch/coll2/'
a=pd.read_csv(S+'allsky_4band_p1bm_frm.csv'); n=pd.read_csv(S+'neo.csv'); a=a[a.band<=2]
w=pd.concat([a.assign(rel='allsky'),n.assign(rel='neo')]); w['yr']=2000+(w.mjd_obs-51544)/365.25
w=w.sort_values('mjd_obs'); v=(w.mjd_obs.diff().fillna(0)>40).cumsum(); w['visit']=v
w['off']=np.hypot((w.crval1-197.23)*np.cos(np.radians(60.55)),w.crval2+60.55)
print(w.groupby('visit').agg(yr=('yr','median'),n=('yr','size'),nw1=('band',lambda x:(x==1).sum()),span=('mjd_obs',lambda x:x.max()-x.min()),q0=('qual_frame',lambda x:(x==0).sum()),off=('off','median')).round(2).to_string())
w.to_csv(S+'wise_frames.csv',index=False)
s=pd.read_csv(S+'spx.csv'); s['h']=np.floor((s.t_min-60676)/182.6); s['yr']=2000+(s.t_min-51544)/365.25
print(s.groupby(['obs_collection','energy_bandpassname']).size().unstack())
x=s[s.energy_bandpassname.str.contains('D4|D5|D6')]
print(np.histogram(x.yr,np.arange(2025,2027.1,1/12.))); print(s.t_min.max())
