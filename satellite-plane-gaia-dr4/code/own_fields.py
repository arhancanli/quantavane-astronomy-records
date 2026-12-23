"""stars around every satellite from Gaia DR3 and DR4 (ESA archive), one query at a time; the number of rows is compared with COUNT(*). Needed only to repeat the own motions. Writes data/fields/."""
import os,sys;os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))));sys.path.insert(0,'code')   # run from anywhere: python code/own_fields.py
import json,time,re,urllib.request,urllib.parse,urllib.error
import numpy as np
def q(sql,n=2000,tries=8,to=90):
    d=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql,MAXREC=n)).encode(); err=''
    for k in range(tries):
        try: return urllib.request.urlopen(urllib.request.Request('https://gea.esac.esa.int/tap-server/tap/sync',d,{'User-Agent':'python-client'}),timeout=to).read().decode()
        except urllib.error.HTTPError as e:
            if e.code==400: return 'ERR400 '+re.sub(r'\s+',' ',e.read().decode('utf8','ignore'))[-900:]
            err='HTTP %d'%e.code
        except Exception as e: err=repr(e)[:80]
        time.sleep(7)
    return 'ERR '+err
os.makedirs('data/fields',exist_ok=True); S=json.load(open('data/sample_dr3.json')); SKIP=('lmc','smc','sagittarius_1','ymca_1','antlia_2')
W=[('ngc_6341',259.2808,43.1359,None)]+[(d['key'],d['ra'],d['dec'],d['rh']) for d in S if d['grp'] in('classical','faint','LMCsat') and d['key'] not in SKIP]
COL='ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,pmra_pmdec_corr,phot_g_mean_mag,bp_rp,astrometric_gof_al,visibility_periods_used'
f='data/fields/meta.json'; meta=json.load(open(f)) if os.path.exists(f) else {}
for k,ra,dec,rh in W:
    R=0.25 if rh is None else max(0.4,min(2.0,4*rh/60)); m=meta.setdefault(k,{'R':R,'ra':ra,'dec':dec})
    if m.get('a0') is None:      # reddening: mean of the DR4 extinction map over 16 pixels
        t=q(f"SELECT AVG(a0_median) AS a, COUNT(*) AS n FROM gaiadr4.total_galactic_extinction_map_opt WHERE healpix_id BETWEEN 16*(IVO_HEALPIX_INDEX(9,{ra},{dec})/16) AND 16*(IVO_HEALPIX_INDEX(9,{ra},{dec})/16)+15 AND num_tracers_used>2")
        try: m['a0']=float(t.splitlines()[1].split(',')[0])
        except Exception: m['a0']=None
    for rel in('gaiadr4','gaiadr3'):
        o=f'data/fields/{k}_{rel}.npz'; G=21.0
        if os.path.exists(o): continue
        while True:
            wh=f"1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{dec},{R})) AND phot_g_mean_mag<{G} AND ruwe<1.4 AND bp_rp BETWEEN -0.7 AND 2.0 AND ABS(parallax)<3.5*parallax_error+0.05 AND ABS(pmra)<6 AND ABS(pmdec)<6 AND pmra_error<1.2"
            n=int(q(f"SELECT COUNT(*) AS n FROM {rel}.gaia_source WHERE {wh}").splitlines()[1])
            if n<=130000: break
            G-=0.5
        L=q(f"SELECT {COL} FROM {rel}.gaia_source WHERE {wh}",n+10,to=170).splitlines()
        if len(L)-1!=n: print(k,rel,'rows',len(L)-1,'count',n); continue
        np.savez_compressed(o,A=np.array([[float(x) if x not in('','null') else np.nan for x in y.split(',')] for y in L[1:]]),G=G); json.dump(meta,open(f,'w'),indent=0); print(k,rel,n,flush=True); time.sleep(1)
json.dump(meta,open(f,'w'),indent=0); print('RESULT fields',len([1 for x in os.listdir('data/fields') if x.endswith('.npz')]),'of',2*len(W))
