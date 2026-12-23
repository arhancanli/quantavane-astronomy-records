"""one request at a time; resumable; keeps a byte count"""
import pandas as pd,os,time,requests,sys
R=requests.Session(); R.headers['User-Agent']='python-client'
S='scratch/coll2/'; H='./'
os.makedirs(S+'wise',exist_ok=True); os.makedirs(S+'spx',exist_ok=True); jobs=[]
w=pd.read_csv(H+'data/wise_sel.csv'); w['k']=w.groupby(['visit','band']).cumcount(); w=w.sort_values(['k','visit','band'])   # breadth first: every visit gets frames early
J1=[(S+'wise/'+r.key+'.fits.gz',r.url+'?center=197.23,-60.556&size=0.47&gzip=true',None) for r in w.itertuples()]
s=pd.read_csv(S+'spxuri.csv').drop_duplicates(['obs_id','energy_bandpassname']); J2=[]
for r in s.itertuples():
    u='https://irsa.ipac.caltech.edu/'+r.uri
    J2.append((S+'spx/%s_%s.part'%(r.obs_id,r.energy_bandpassname[-2:]),u+'?center=197.23,-60.556&size=0.5',800000))
seen={}
for f,u,c in J2: seen.setdefault(f[-7:-5],u)
J2=[(S+'spx/full_%s.fits'%k,u,None) for k,u in seen.items()]+J2
J3=[(f.replace('/spx/','/spx3/'),u.replace('center=197.23,-60.556&size=0.5','center=196.8465,-60.7664&size=0.045'),110000) for f,u,c in J2 if c]; os.makedirs(S+'spx3',exist_ok=True)      # S03 lies in the corner outside the turned cutouts
jobs={'wise':J1,'spx':J2,'spx3':J3}[sys.argv[1]]; tot=0; bad=0; t0=time.time(); print('START',len(jobs),flush=True)
for i,(f,u,cap) in enumerate(jobs):
    if os.path.exists(f) or os.path.exists(f+'.none'): continue
    for k in range(3):
        try:
            with R.get(u,stream=True,timeout=90) as q:
                if q.status_code==422: bad+=1; open(f+'.none','w').close(); break          # star not on this image
                if q.status_code!=200: raise IOError(str(q.status_code)+' '+q.text[:80])
                d=b''
                for c in q.iter_content(65536):
                    d+=c
                    if cap and len(d)>=cap: break
            open(f+'.tmp','wb').write(d); os.rename(f+'.tmp',f); tot+=len(d); break
        except Exception as e: err=repr(e)[:150]; time.sleep(5*(k+1))
    else: bad+=1; print('FAIL',u,err,flush=True)
    if i%20==0: print(i,'%.0f MB %.0f s bad %d'%(tot/1e6,time.time()-t0,bad),flush=True)
print('RESULT done %.0f MB %.0f s bad %d'%(tot/1e6,time.time()-t0,bad),flush=True)
