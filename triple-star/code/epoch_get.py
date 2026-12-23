import sys,json
sys.path.insert(0,'../../common')
import gaia_epoch as g
for tag,sid in (('421','5772491919057111424'),('170','2071793203160079488')):
    for t in ('Photometry/EpochPhotometry','Spectroscopy/RvsEpochParametersSingle'):
        try:
            r=g.rows(t,sid); json.dump(r,open(f"data/epoch_{t.split('/')[1]}_{tag}.json",'w'),default=str); print(tag,t,len(r),'%.0f MB'%g.rows.mb, list(r[0].keys())[:60] if r else '',flush=True)
        except Exception as e: print(tag,t,repr(e)[:200],flush=True)
