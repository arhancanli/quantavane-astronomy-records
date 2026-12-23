import sys,csv,urllib.request,urllib.parse,time
S='scratch/coll2/'
H='./'
st=list(csv.DictReader(open(H+'blind.csv')))
circ=' OR '.join("1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%s,%s,0.0111))"%(r['ra_deg'],r['dec_deg']) for r in st)
sql="SELECT source_id,ra,dec,pmra,pmdec,parallax,ref_epoch,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',197.23,-60.55,0.36)) AND (phot_g_mean_mag<16.5 OR phot_rp_mean_mag<15 OR "+circ+")"
d=urllib.parse.urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=sql,MAXREC=100000)).encode()
for k in range(6):
    try:
        t=urllib.request.urlopen(urllib.request.Request("https://gea.esac.esa.int/tap-server/tap/sync",d,{"User-Agent":"python-client"}),timeout=80).read().decode(); open(H+'data/gaia_field.csv','w').write(t); print(len(t.splitlines()),'lines'); print(t[:400]); break
    except urllib.error.HTTPError as e: print(e.code,e.read()[-300:]); 
    except Exception as e: print(repr(e)[:200])
    time.sleep(8)
