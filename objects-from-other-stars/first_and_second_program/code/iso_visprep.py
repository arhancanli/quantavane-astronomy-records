"""Visits into small arrays. arg: name db|parquet"""
import sys,os,sqlite3,numpy as np
COL=dict(u=2.3,g=.55,r=0.,i=-.2,z=-.3,y=-.35); name=sys.argv[1]
def save(name,ra,dec,mjd,band,m5,see,t):
    col=np.array([COL.get(str(b)[:1],9.) for b in band]); m5=np.array(m5,float); k=np.isfinite(np.array(ra,float))&np.isfinite(m5)&(col<9)&(m5>18)
    f=lambda x:np.asarray(x,float)[k]; np.savez('data/%s.npz'%name,ra=f(ra),dec=f(dec),mjd=f(mjd),col=col[k],m5=m5[k],see=np.nan_to_num(f(see),nan=1.1),texp=f(t)); print(name,'visits kept',k.sum(),'of',len(k),'mjd %.2f-%.2f'%(f(mjd).min(),f(mjd).max()),'nights',len(np.unique(np.floor(f(mjd)-.6))))
if sys.argv[2]=='db':
    q=sqlite3.connect('file:%s?mode=ro'%sys.argv[3],uri=True); tb=[r[0] for r in q.execute("select name from sqlite_master where type='table'")]; cols=[r[1] for r in q.execute('pragma table_info(observations)')] if 'observations' in tb else []
    print(tb,len(cols)); pr=[x for x in ('science_program','observation_reason') if x in cols]; print(q.execute('select %s,count(*),min(observationStartMJD),max(observationStartMJD) from observations group by 1 order by 2 desc limit 14'%(pr[0] if pr else "'x'")).fetchall())
    ex=next(x for x in ('visitExposureTime','exp_time','shut_time') if x in cols); r=q.execute('select fieldRA,fieldDec,observationStartMJD,%s,fiveSigmaDepth,seeingFwhmEff,%s from observations'%('band' if 'band' in cols else 'filter',ex)).fetchall(); save(name,*[list(x) for x in zip(*r)])
else:
    import pyarrow.parquet as pq; R=[[] for _ in range(7)]; prog={}
    for f in sorted(os.listdir('data/visits')):
        if not f.endswith('.parquet') or f<sys.argv[3]: continue
        d=pq.read_table('data/visits/'+f).to_pandas(); d=d[d.img_type.isin(['science','acq'])] if 'img_type' in d else d
        for a,b in d.science_program.value_counts().items(): prog[a]=prog.get(a,0)+b
        m=d['fiveSigmaDepth'] if 'fiveSigmaDepth' in d else d['stats_mag_lim_median']
        for l,x in zip(R,(d.s_ra,d.s_dec,d.obs_start_mjd,d.band,m,d['seeingFwhmEff'] if 'seeingFwhmEff' in d else 0*d.s_ra+1.1,d.exp_time)): l.extend(list(x))
    print(sorted(prog.items(),key=lambda x:-x[1])[:8]); save(name,*R)
