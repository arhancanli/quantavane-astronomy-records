import pandas as pd,numpy as np
from matplotlib.path import Path
S='scratch/coll2/'; H='./'
w=pd.read_csv(S+'wise_frames.csv',dtype={'scan_id':str,'scangrp':str}); st=pd.read_csv(H+'blind.csv'); c=np.cos(np.radians(60.55))
pt=np.c_[(st.ra_deg-197.23)*c,st.dec_deg+60.55]
rows=[]
for (v,b),g in w.groupby(['visit','band']):
    g=g.reset_index(drop=True); M=[]
    for _,r in g.iterrows():
        q=np.array([[(r['ra%d'%i]-197.23)*c,r['dec%d'%i]+60.55] for i in (1,2,3,4)]); q=q.mean(0)+(q-q.mean(0))*0.97
        M.append(Path(q).contains_points(pt))
    M=np.array(M); q=g.qual_frame.values; cnt=np.zeros(12); pick=[]; avail=[i for i in range(len(g)) if q[i]>0]
    if len(avail)<4: avail=list(range(len(g)))
    nmax=99 if v<2 else 9      # all usable 2010 exposures: that epoch has its own beam
    while avail and len(pick)<nmax:
        gain=[(M[i]*np.clip(8-cnt,0.2,8)).sum() for i in avail]; j=avail.pop(int(np.argmax(gain))); pick.append(j); cnt+=M[j]
    rows.append(g.loc[pick].assign(ncov=M[pick].sum(1))); 
    if b==1: print(v,len(g),len(pick),'per star',cnt.astype(int))
o=pd.concat(rows); 
def url(r):
    base='https://irsa.ipac.caltech.edu/ibe/data/wise/'+('allsky/4band_p1bm_frm' if r.rel=='allsky' else 'neowiser/p1bm_frm'); fr='%03d'%r.frame_num
    return f'{base}/{r.scangrp}/{r.scan_id}/{fr}/{r.scan_id}{fr}-w{r.band}-int-1b.fits'
o['url']=o.apply(url,axis=1); o['key']=o.scan_id+o.frame_num.map('{:03d}'.format)+'-w'+o.band.astype(str); o.to_csv(H+'data/wise_sel.csv',index=False); print(len(o))
