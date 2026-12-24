"""Fresh DR4 rows for ALL colour-selected stars around the spur (no cut on motion beyond the +-2 mas/yr box of the public table), one query at a time."""
import urllib.request,urllib.parse,time,os,sys; from r_common import *
ids=open(C+'/ids.txt').read().split(); f=C+'/dr4_box.csv'; done={l.split(',')[0] for l in open(f)} if os.path.exists(f) else set(); ids=[i for i in ids if i not in done]; t0=time.time()
cols='source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,pmra_pmdec_corr,phot_g_mean_mag,bp_rp,ruwe,unreliable_astrometry,radial_velocity,radial_velocity_error'
for i in range(0,len(ids),500):
    if time.time()-t0>600: break
    q="select n.dr3_source_id,n.angular_distance,"+','.join('s.'+c for c in cols.split(','))+" from gaiadr4.dr3_neighbourhood n join gaiadr4.gaia_source s on s.source_id=n.source_id where n.dr3_source_id in ("+','.join(ids[i:i+500])+")"
    try: t=urllib.request.urlopen(urllib.request.Request("https://gea.esac.esa.int/tap-server/tap/sync",urllib.parse.urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q,MAXREC=5000)).encode(),{"User-Agent":"python-client"}),timeout=80).read().decode()
    except urllib.error.HTTPError as e: print('HTTP',e.code,e.read()[:300]); break
    except Exception as e: print(repr(e)[:100]); time.sleep(5); continue
    X=t.strip().split('\n'); new=not os.path.exists(f); o=open(f,'a'); o.write('\n'.join(X if new else X[1:])+'\n'); o.close(); print(i,len(X)-1,int(time.time()-t0),'s',flush=True); time.sleep(1)
print('RESULT rows',sum(1 for _ in open(f))-1,'distinct dr3',len({l.split(',')[0] for l in open(f)})-1)
