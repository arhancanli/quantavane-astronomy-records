import urllib.request,urllib.parse,ssl,certifi,time,sys,csv,io,json,re
C=ssl.create_default_context(cafile=certifi.where())
def g(u,to=50,n=None,data=None,h={}):
    r=urllib.request.urlopen(urllib.request.Request(u,data=data,headers={'User-Agent':'python-client',**h}),timeout=to,context=C); return r.status,(r.read(n) if n else r.read())
T=dict(J195819=(299.58151,37.85290),J085453=(133.72105,-41.44300))
def tr(name,f):
    t0=time.time()
    try: x=f()
    except Exception as e: x='NOT ANSWERED '+repr(e)[:160]
    print('##',name,'%.0f s'%(time.time()-t0),x,flush=True)
def alerts():
    for u in ('http://gsaweb.ast.cam.ac.uk/alerts/alerts.csv','https://gsaweb.ast.cam.ac.uk/alerts/alerts.csv'):
        try: s,b=g(u,55); break
        except Exception as e: print(u,repr(e)[:120])
    open('dl/gaia_alerts.csv','wb').write(b); return s,len(b),b[:200]
def alerts_match():
    R=list(csv.DictReader(io.StringIO(open('dl/gaia_alerts.csv').read()))); k=list(R[0]); ra=[x for x in k if 'ra' in x.lower().split('deg')[0] or 'RaDeg' in x][0]; de=[x for x in k if 'dec' in x.lower()][0]
    o={'rows':len(R),'cols':k,'last':R[0],'first':R[-1]}
    import math
    for n,(a,d) in dict(T,ctl_Gaia20ehk=(None,None)).items():
        if a is None: o[n]=[r for r in R if any('Gaia20ehk' in str(v) for v in r.values())]; continue
        q=sorted((math.hypot((float(r[ra])-a)*math.cos(math.radians(d)),float(r[de])-d)*3600,list(r.values())[:6]) for r in R); o[n]=q[:2]
    return json.dumps(o)[:2500]
def simbad(h):
    def f():
        o=[]
        for n,(a,d) in (('CONTROL Vega',(279.23473,38.78369)),*T.items()):
            s,b=g(f'https://{h}/simbad/sim-coo?'+urllib.parse.urlencode(dict(Coord=f'{a} {d:+}',CooFrame='FK5',CooEpoch=2000,CooEqui=2000,Radius=5,**{'Radius.unit':'arcsec','output.format':'ASCII'})),25); o.append((n,s,' '.join(b.decode('utf8','ignore').split())[:350]))
            time.sleep(1.5)
        return o
    return f
def tapsim(h):
    def f():
        o=[]
        for n,(a,d) in (('CONTROL Vega',(279.23473,38.78369)),*T.items()):
            q=f"SELECT main_id,otype,sp_type,rvz_radvel,nbref FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a},{d},0.0014))=1"
            s,b=g(f'https://{h}/simbad/sim-tap/sync?'+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)),25); o.append((n,s,b.decode('utf8','ignore')[:300])); time.sleep(1.5)
        return o
    return f
def irsa(q): return lambda: g('https://irsa.ipac.caltech.edu/TAP/sync',100,data=urllib.parse.urlencode(dict(QUERY=q,FORMAT='csv')).encode())[1].decode()[:1500]
tr('alerts',alerts); tr('alerts match',alerts_match)
tr('simbad strasbg',simbad('simbad.u-strasbg.fr')); tr('simbad cds.unistra tap',tapsim('simbad.cds.unistra.fr')); tr('simbad idia',simbad('simbad.idia.ac.za'))
tr('irsa tables wtp',irsa("select table_name,description from TAP_SCHEMA.tables where table_name like '%wtp%' or table_name like '%transient%' or description like '%WTP%' or description like '%Transients Project%'")); tr('irsa tables count + unwise/neowise',irsa("select table_name from TAP_SCHEMA.tables where table_name like '%neowise%' or table_name like '%unwise%' or table_name like '%varwise%'"))
print('RESULT g1 end',time.ctime())
