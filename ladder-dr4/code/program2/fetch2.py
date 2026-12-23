import urllib.request,urllib.parse,csv,io,os,re,time,sys,math,random
D=os.path.abspath(os.environ.get('WORK','work'))+'/program2/'; os.makedirs(D+'g',exist_ok=True)
def q(sql,f,n=5):
    f=D+'g/'+f
    if os.path.exists(f): return list(csv.DictReader(open(f)))
    for k in range(n):
        try:
            r=urllib.request.urlopen(urllib.request.Request('https://gea.esac.esa.int/tap-server/tap/sync',urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=200000,QUERY=sql)).encode(),{'User-Agent':'python-client'}),timeout=170).read().decode()
            if r.startswith('<'): raise RuntimeError(re.sub(r'<[^>]+>',' ',r)[-400:])
            open(f,'w').write(r); time.sleep(.6); return list(csv.DictReader(io.StringIO(r)))
        except Exception as e: print('retry',f[-20:],str(e)[:300],flush=True); time.sleep(8*(k+1))
    print('FAILED',f,flush=True); return []
def tsv(f):
    L=[l.rstrip('\n') for l in open(D+f) if l.strip() and l[0]!='#']; h=L[0].split('\t'); return [dict(zip(h,[c.strip() for c in l.split('\t')])) for l in L[3:]]
nm=lambda s: re.sub(r'\bV0+','V',re.sub(r'[\s\-]+',' ',s.strip()).upper())
A4='a.source_id,a.ra,a.dec,a.astro_pipeline,a.astrometric_params,a.quality_flag,a.parallax,a.parallax_error,a.pmra,a.pmdec,a.pmra_error,a.pmdec_error,a.tentative_parallax_bias as z,a.nu_eff_used_in_astrometry as nueff,a.pseudocolour,a.unreliable_astrometry as unrel,a.astrometric_gof_al as gof,a.ruwe,g.phot_g_mean_mag as gmag,g.bp_rp,g.parallax as gparallax,g.astrometry_origin'
F4='gaiadr4.all_source_astrometry a join gaiadr4.gaia_source g on a.source_id=g.source_id'
A3='source_id,ra,dec,ecl_lat,astrometric_params_solved,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,nu_eff_used_in_astrometry as nueff,pseudocolour,astrometric_gof_al as gof,ruwe,phot_g_mean_mag as gmag,bp_rp'
if __name__=='__main__':
    t0=time.time()
    # Cepheids: DR3 numbers of the field stars (table7); cluster ones by position
    c7={nm(r['Cepheid']):r for r in tsv('cra_table7.tsv')}; t10={nm(r['Cepheid']):r for r in tsv('cra_table10.tsv')}
    ids=sorted({r['GaiaDR3'] for r in c7.values()})
    for i in range(0,len(ids),300):
        s=','.join(ids[i:i+300]); q(f'select n.dr3_source_id,n.angular_distance,{A4} from gaiadr4.dr3_neighbourhood n join gaiadr4.all_source_astrometry a on a.source_id=n.source_id join gaiadr4.gaia_source g on a.source_id=g.source_id where n.dr3_source_id in ({s})',f'cep4_{i}.csv'); q(f'select {A3} from gaiadr3.gaia_source where source_id in ({s})',f'cep3_{i}.csv')
    G4='g.source_id,g.ra,g.dec,g.astrometric_params,g.parallax,g.parallax_error,g.pmra,g.pmdec,g.pmra_error,g.pmdec_error,g.tentative_parallax_bias as z,g.nu_eff_used_in_astrometry as nueff,g.pseudocolour,g.unreliable_astrometry as unrel,g.astrometric_gof_al as gof,g.ruwe,g.phot_g_mean_mag as gmag,g.bp_rp,g.astrometry_origin'
    T=tsv('cra_table2-4.tsv')
    v=q("select v.source_id,g.ra,g.dec,g.phot_g_mean_mag as gmag from gaiadr4.vari_cepheid v join gaiadr4.gaia_source g on g.source_id=v.source_id where g.phot_g_mean_mag<13",'vcep.csv'); print('DR4 cepheid list',len(v),flush=True)
    m={}
    for r in t10.values():
        a,d=float(r['_RA']),float(r['_DE']); best=min(v,key=lambda s:(math.cos(math.radians(d))*(float(s['ra'])-a))**2+(float(s['dec'])-d)**2)
        sep=3600*math.hypot(math.cos(math.radians(d))*(float(best['ra'])-a),float(best['dec'])-d); m[nm(r['Cepheid'])]=(best['source_id'],sep)
    print({k:round(x[1],2) for k,x in m.items()},flush=True)
    with open(D+'cc_ids.csv','w') as fo: fo.write('name,id4,sep\n'); [fo.write(f'{k},{x[0]},{x[1]:.3f}\n') for k,x in m.items()]
    s=','.join(x[0] for x in m.values()); w4=q(f'select {A4} from {F4} where a.source_id in ({s})','cc4.csv'); q(f'select n.source_id as id4,n.angular_distance,s.* from gaiadr4.dr3_neighbourhood n join (select {A3} from gaiadr3.gaia_source) s on s.source_id=n.dr3_source_id where n.source_id in ({s})','cc3.csv')
    print('cepheids done',len(w4),round(time.time()-t0),flush=True)
    # part b: Cantat-Gaudin 2020 members
    M=tsv('cg20_members.tsv'); C={}
    for r in M:
        if r['Gmag']: C.setdefault(r['Cluster'],[]).append(r)
    P={r['Cluster']:float(r['plx'] or 0) for r in tsv('cg20_clusters.tsv')}; rnd=random.Random(20261223); want=[]; nb=0
    for c in sorted(C):
        g=[(float(r['Gmag']),float(r['BP-RP'] or -9),r) for r in C[c]]; b=[x for x in g if x[0]<11.5 and x[0]>5]; f=[x for x in g if 13.5<x[0]<17]
        if P.get(c,0)>.2 and len(f)>=15 and any(6<=x[0]<10.9 and .95<=x[1]<=2.6 for x in b):
            nb+=1; rnd.shuffle(f); want+=[(c,x[2]) for x in b+f[:60]]
    print('clusters',nb,'stars',len(want),flush=True)
    with open(D+'cg_want.csv','w') as fo: fo.write('cluster,dr2,ra,dec,g,bprp,proba\n'); [fo.write(f"{c},{r['GaiaDR2']},{r['RA_ICRS']},{r['DE_ICRS']},{r['Gmag']},{r['BP-RP']},{r['proba']}\n") for c,r in want]
    ids=sorted({r['GaiaDR2'] for c,r in want})
    for i in range(0,len(ids),1000):
        s=','.join(ids[i:i+1000])
        q(f'select m.dr2_source_id,m.angular_distance as ad23,m.magnitude_difference as dm23,m.dr3_source_id,n.angular_distance as ad34,{A4} from gaiadr3.dr2_neighbourhood m join gaiadr4.dr3_neighbourhood n on n.dr3_source_id=m.dr3_source_id join gaiadr4.all_source_astrometry a on a.source_id=n.source_id join gaiadr4.gaia_source g on a.source_id=g.source_id where m.dr2_source_id in ({s})',f'cg4_{i//1000:03d}.csv')
        if i==0: print('first cg batch',round(time.time()-t0),flush=True)
    for i in range(0,len(ids),1000):
        s=','.join(ids[i:i+1000])
        if sys.argv[1:]!=['B']: continue
        q(f"select m.dr2_source_id,m.angular_distance as ad23,m.magnitude_difference as dm23,{','.join('s.'+x for x in A3.split(','))} from gaiadr3.dr2_neighbourhood m join gaiadr3.gaia_source s on s.source_id=m.dr3_source_id where m.dr2_source_id in ({s})",f'cg3_{i//1000:03d}.csv')
    seen={}
    for dr in ('4','3'):
      for r in T:
        cl=re.sub(r'\W','_',r['Cluster'])
        if cl+dr in seen or int(r['recno'])>34: continue
        seen[cl+dr]=1; px=float(r['plxCl'])/1000; R=min(.6,math.degrees(10*px/1000)); a,d,pa,pd=(float(r[k]) for k in('RAJ2000','DEJ2000','pmRACl','pmDECl'))
        w=f"1=contains(point(g.ra,g.dec),circle({a},{d},{R:.4f})) and g.pmra between {pa-1} and {pa+1} and g.pmdec between {pd-1} and {pd+1} and g.phot_g_mean_mag<17.5"
        if dr=='4': q(f'select {G4} from gaiadr4.gaia_source g where {w}',f'cl4_{cl}.csv')
        else: q(f'select {A3} from gaiadr3.gaia_source g where {w}',f'cl3_{cl}.csv')
      print('cones DR',dr,round(time.time()-t0),flush=True)
    print('RESULT all done',round(time.time()-t0),flush=True)
