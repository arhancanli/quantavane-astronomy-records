"""Gaia DR3 and DR4 orbits of the star of TOI-6806 b (TIC 144327080, Gaia DR3 6524854122121032576), read from the public Gaia archive with plain ADQL requests"""
import urllib.request,urllib.parse,csv,io,time
def q(sql):
    d=urllib.parse.urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=sql,MAXREC=20)).encode()
    for k in range(4):
        try: return urllib.request.urlopen(urllib.request.Request("https://gea.esac.esa.int/tap-server/tap/sync",d,{"User-Agent":"python-client"}),timeout=60).read().decode()
        except Exception as e: err=repr(e)[:90]; time.sleep(5)
    return "ERR "+err
S='6524854122121032576'
for dr in ('gaiadr3','gaiadr4'):
    t=q(f"select * from {dr}.nss_two_body_orbit where source_id={S}")
    if t.startswith('ERR'): print(dr,t[:200]); continue
    for r in csv.DictReader(io.StringIO(t)): print(dr,{k:v for k,v in r.items() if v and any(s in k for s in ('nss_solution','period','eccen','amplitude','inclination','significance','velocity','a_thiele','goodness'))})
print('gaiadr4 source',q(f"select source_id,phot_g_mean_mag,parallax,parallax_error,ruwe,radial_velocity,radial_velocity_error,rv_nb_transits,non_single_star from gaiadr4.gaia_source where source_id={S}"))
