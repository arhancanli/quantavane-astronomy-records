"""Cross-check with the NEOWISE single-exposure catalogue (other people's pipeline), all twelve stars alike."""
import requests,io,numpy as np,pandas as pd,time
H='./'; st=pd.read_csv(H+'blind.csv'); out=[]
import sys; st=st[st.label.isin(sys.argv[1:])] if len(sys.argv)>1 else st
for r in st.itertuples():
    for a in range(3):
        try:
            q=requests.get('https://irsa.ipac.caltech.edu/TAP/sync',params=dict(FORMAT='CSV',QUERY="select ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,nb from neowiser_p1bs_psd where contains(point('ICRS',ra,dec),circle('ICRS',%.6f,%.6f,0.0009))=1"%(r.ra_deg,r.dec_deg)),headers={'User-Agent':'python-client'},timeout=85); d=pd.read_csv(io.StringIO(q.text)); break
        except Exception as e: d=None; print(r.label,repr(e)[:80]); time.sleep(5)
    if d is None or 'mjd' not in d: print(r.label,'no answer'); continue
    d=d[d.qual_frame>0].copy(); d['v']=np.floor((d.mjd-56600)/182.6); m=d.groupby('v').agg(yr=('mjd',lambda x:2000+(x.mean()-51544.5)/365.25),n=('mjd','size'),w1=('w1mpro','median'),w2=('w2mpro','median')); m=m[m.n>=3]; print(r.label,len(d),' '.join('%.1f:%.2f/%.2f'%(a.yr,a.w1,a.w2) for a in m.itertuples()),flush=True); out.append(m.assign(star=r.label))
pd.concat(out).round(3).to_csv(H+'data/neowise_catalogue_check.csv',index=False)
