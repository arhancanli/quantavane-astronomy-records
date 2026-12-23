"""check2: Gaia DR4 epoch photometry, epoch velocities and source rows of the five claims, from the bulk mirror (own reading)."""
import sys,json,time; sys.path.insert(0,'astronomy-planets/code'); import gaia_epoch as ge
S='scratch/c2b/'; ID=dict(J195819='2072252760335820928',J085453='5524663853586024832',J184714='4518641122550725504',J201112='2062467901425802368',J063105='942553014312992000'); O={}
for n,s in ID.items():
    for t in ('Photometry/EpochPhotometry','Variability/VariSummary','Spectroscopy/RvsEpochParametersSingle'):
        try: r=ge.rows(t,s); print(n,t,len(r),'%.0f MB'%ge.rows.mb,(list(r[0].keys())[:80] if r and n=='J195819' else ''),time.ctime(),flush=True); O[n+'|'+t]=r
        except Exception as e: print(n,t,'ERR',repr(e)[:150],flush=True)
    json.dump(O,open(S+'gaia5.json','w'),default=str)
print('RESULT gaia end')
