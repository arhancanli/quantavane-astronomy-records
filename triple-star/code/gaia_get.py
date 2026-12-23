import urllib.request,urllib.parse,time,sys,os
def q(sql,out,n=5000):
    if os.path.exists(out): return open(out).read()
    d=urllib.parse.urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=sql,MAXREC=n)).encode()
    for k in range(12):
        try:
            s=urllib.request.urlopen(urllib.request.Request("https://gea.esac.esa.int/tap-server/tap/sync",d,{"User-Agent":"python-client"}),timeout=80).read().decode()
            open(out,'w').write(s); return s
        except urllib.error.HTTPError as e:
            t=e.read().decode('utf8','ignore'); print('HTTP',e.code,t[-400:] if e.code==400 else '',flush=True)
            if e.code==400: return ''
        except Exception as e: print(repr(e)[:90],flush=True)
        time.sleep(10)
    return ''
for tag,sid,ra,de in (('421','5772491919057111424',216.84146617,-82.49878378),('170','2071793203160079488',298.06383432922524,37.00158872156929)):
    s=q(f"select source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,radial_velocity,radial_velocity_error,rv_nb_transits,vbroad,vbroad_error,rv_renormalised_gof,ipd_frac_multi_peak,rvs_spec_sig_to_noise from gaiadr4.gaia_source where contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},0.0195))=1",f'data/gaia_cone_{tag}.csv'); print(tag,'cone rows',s.count('\n')-1,flush=True)
    for tab in ('ap_xp','nss_two_body_orbit','vari_eclipsing_binary','vari_summary'):
        s=q(f"select * from gaiadr4.{tab} where source_id={sid}",f'data/gaia_{tab}_{tag}.csv'); print(tag,tab,s.count('\n')-1,flush=True)
print('DONE')
