import json,os,sys,csv,time,urllib.request,urllib.parse; H=os.path.expanduser('WORK/'); sys.path.insert(0,H+'astronomy-planets/code'); from tapr import q
O=H+'astronomy-big/confirm/triple421/'; U='https://asassn-v3.ifa.hawaii.edu/v3/'
def g(u): return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client'}),timeout=100).read()
s=q("select source_id,ra,dec,phot_g_mean_mag as g,bp_rp,phot_variable_flag as v,distance(point(ra,dec),point(216.84147,-82.49878)) as d from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle(216.84147,-82.49878,0.35)) and phot_g_mean_mag between 12.7 and 13.15 order by d"); C=[r for r in csv.DictReader(s.splitlines()) if r['source_id']!='5772491919057111424'] if not s.startswith('ERR') else print(s[-200:]); C=C[:4]
print([(r['source_id'],r['g'][:5],r['v'],round(float(r['d'])*60,1)) for r in C])
for n,ra,dec in [('star',216.84147,-82.49878)]+[('comp%d'%i,float(r['ra']),float(r['dec'])) for i,r in enumerate(C)]:
    R=json.loads(g(U+'stars/cone?'+urllib.parse.urlencode(dict(ra=ra,dec=dec,r=20))))['rows']; time.sleep(1.5)
    if not R: print(n,'none'); continue
    x=min(R,key=lambda x:x['sep_arcsec']); b=g(U+'stars/%d/lc?format=csv&exclude_quality=0x617'%x['star_id']); open(O+n+'.csv','wb').write(b); print(n,x['star_id'],round(x['sep_arcsec'],1),x.get('mag'),'rows',b.count(b'\n'),flush=True); time.sleep(2)
