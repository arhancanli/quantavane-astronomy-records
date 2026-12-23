import urllib.request,urllib.parse,time,re,os,csv,io
D=os.path.abspath(os.environ.get('WORK','work'))+'/program2/g/'; U='https://gea.esac.esa.int/tap-server/tap/async'; H={'User-Agent':'python-client'}
def job(sql,f):
    if os.path.exists(D+f): return
    r=urllib.request.urlopen(urllib.request.Request(U,urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',PHASE='RUN',QUERY=sql)).encode(),H),timeout=60); u=r.geturl(); t=time.time()
    while time.time()-t<1500:
        p=urllib.request.urlopen(urllib.request.Request(u+'/phase',headers=H),timeout=60).read().decode().strip()
        if p in('COMPLETED','ERROR','ABORTED'): break
        time.sleep(10)
    if p!='COMPLETED': print('job',f,p,re.sub(r'<[^>]+>',' ',urllib.request.urlopen(u+'/error').read().decode())[-400:],flush=True); return
    d=urllib.request.urlopen(urllib.request.Request(u+'/results/result',headers=H),timeout=300).read().decode(); open(D+f,'w').write(d); print(f,d.count('\n'),round(time.time()-t),flush=True)
job("select column_name from tap_schema.columns where table_name='gaiadr4.gaia_crf4'",'crf4_cols.csv'); print(open(D+'crf4_cols.csv').read().replace('\n',' ')[:600],flush=True)
job("select g.source_id,g.l,g.b,g.parallax,g.parallax_error,g.tentative_parallax_bias as z,g.phot_g_mean_mag as gmag,g.astrometric_gof_al as gof,g.unreliable_astrometry as unrel from gaiadr4.gaia_crf4 c join gaiadr4.gaia_source g on g.source_id=c.source_id where g.b between -15 and 15 and g.phot_g_mean_mag<20 and g.astrometry_origin='all_source_astrometry'",'qso_lowb.csv')
job("select k,count(*) as n,sum(w) as sw,sum(w*p) as swp from (select floor(abs(g.b)/5) as k,1/(g.parallax_error*g.parallax_error) as w,g.parallax-g.tentative_parallax_bias as p from gaiadr4.gaia_crf4 c join gaiadr4.gaia_source g on g.source_id=c.source_id where g.phot_g_mean_mag<19 and g.astrometric_gof_al<4 and g.astrometry_origin='all_source_astrometry') t group by k",'qso_bins.csv')
print('RESULT quasars done',flush=True)
