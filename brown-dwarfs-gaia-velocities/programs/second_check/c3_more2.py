import csv,json,collections,glob,os,re,urllib.request,urllib.parse,sys; sys.path.insert(0,'PATH_TO_TAP_HELPER')
from tapr import q
C=collections.Counter; R=list(csv.DictReader(open('../release/tables/all_265_stars.csv')))
K={}
for l in open('../data/rv/k21_table1.tsv'):
    a=[x.strip() for x in l.split('\t')]
    if len(a)>5 and a[1].startswith('2M'): K[a[1]]=a[4]
c=[r for r in R if r['contradicted']]; print('Kounkel stars',len(K),'| of the 93 in it',sum(r['apogee_id'] in K for r in c),dict(C(r['result_first_run'] for r in c if r['apogee_id'] in K)),'| passes in it',sum(r['apogee_id'] in K for r in R if r['result_first_run']=='passes'),'undecided in it',sum(r['apogee_id'] in K for r in R if r['result_first_run']=='undecided')); print('five:',{n:K.get(a) for n,a in dict(a54='2M19333940+3931372',a7920='2M23525775-1820023',a2359='2M13003419+2843268',b150='2M03512993+2353572',b1920='2M11485250+5445584').items()})
print(q("select source_id,gaia_candidate_id,p_dark,m2_dark,strict_sample from gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 where source_id in (4879850208590379904,66481837433947392,841645575191461504)",9,3,90))
print(q("select count(*) as n from gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 where gaia_candidate_id like 'Gaia-BDASOI%'",9,3,90))
base='../data/riv/vg/x/CraigVG-gaia-dr4-bd-archival-rv-300abc5/'
for s in ('4879850208590379904','2052469973468984192','1463873121044222848','834923367257321856','31251045334952960','1935133906477014016','4258375617747092864'):
    for f in glob.glob(base+'**/*.*',recursive=True):
        if os.path.getsize(f)>4e6 or not f.endswith(('csv','md','json')): continue
        for l in open(f,errors='ignore'):
            if s in l: print(s[-6:],os.path.basename(f),l[:230].strip()); break
t=open(base+'README.md').read(); print([t[m.start()-160:m.end()+200].replace('\n',' ') for m in re.finditer('refut',t)][:2])
def tap(q):
    d=urllib.parse.urlencode(dict(request='doQuery',lang='adql',format='tsv',query=q)).encode()
    try: return urllib.request.urlopen(urllib.request.Request('https://simbad.idia.ac.za/simbad/sim-tap/sync',d,{'User-Agent':'research-script'}),timeout=100).read().decode()
    except urllib.error.HTTPError as e: return 'ERR '+re.sub(r'<[^>]+>|\s+',' ',e.read().decode('utf8','ignore'))[:300]
for n in ('Ross 1063','UCAC4 594-048567','V* V677 Tau','BD+29  2346'):
    r=tap(f"SELECT ref.bibcode,ref.title FROM ident JOIN has_ref ON has_ref.oidref=ident.oidref JOIN ref ON ref.oidbib=has_ref.oidbibref WHERE ident.id='{n}'").split('\n')[1:]; r=[x for x in sorted(r,key=lambda x:x[1:5],reverse=True) if x]; print('##',n,len(r)); [print('  ',x[:170]) for x in r[:60] if n!='V* V677 Tau' and (re.search('binar|spectroscop|radial|veloc|compan|multipl|activ|emission|rotation|brown|Coma|Melotte',x,re.I) or len(r)<8)][:12]
