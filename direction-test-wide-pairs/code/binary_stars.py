"""How the column dr4_binary of pairs.csv.gz was made (version 2).  Asks ESA's archive, by an uploaded list, about every star of the table; a batch counts only
if every star comes back and if two known members of each table, sent along, are found again.
For version 2 this was done for 64,000 stars; for all others the flag was read together with the three supplement tables and the solution types that ESA lists as missing from the
flag.  Where both ways were used they agree for every star.  usage: binary_stars.py OUTPUT.csv   (about 40 minutes, one query at a time)"""
import sys,os,csv,gzip,io,time,uuid,urllib.request
U='https://gea.esac.esa.int/tap-server/tap/sync';T=[t+x for t in ('nss_two_body_orbit','nss_acceleration_astro','nss_multiple_orbits') for x in ('','_supp')]+['nss_non_linear_spectro','nss_vim_fl']
def ask(sql,ids=(1,)):
    v='<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="t"><FIELD name="sid" datatype="long"/><DATA><TABLEDATA>'+''.join(f'<TR><TD>{i}</TD></TR>' for i in ids)+'</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>'
    b=uuid.uuid4().hex;q=''.join(f'--{b}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{w}\r\n' for k,w in dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=400000,UPLOAD='t,param:t1',QUERY=sql).items())
    q+=f'--{b}\r\nContent-Disposition: form-data; name="t1"; filename="t1.xml"\r\nContent-Type: application/x-votable+xml\r\n\r\n{v}\r\n--{b}--\r\n'
    for k in range(6):
        try: return list(csv.DictReader(io.StringIO(urllib.request.urlopen(urllib.request.Request(U,q.encode(),{'User-Agent':'python-client','Content-Type':'multipart/form-data; boundary='+b}),timeout=175).read().decode())))
        except Exception as e: err=e;time.sleep(10)
    raise SystemExit(f'archive did not answer: {err}')
def kind(tab,typ):
    """1 astrometric, 2 spectroscopic, 4 eclipsing"""
    k=4*('Eclips' in typ)|2*('spectro' in tab or any(w in typ for w in ('SB1','SB2','Spectro','Pulsation')));return k|(1 if not k or 'Astro' in typ else 0)
def main(out):
    H=os.path.dirname(os.path.abspath(__file__));s=sorted({int(x) for l in gzip.open(os.path.join(H,'..','data','pairs.csv.gz'),'rt') if l[0]!='s' for x in l.split(',')[1:3]})
    known={t:[int(r['source_id']) for r in ask(f'select top 2 source_id from gaiadr4.{t}')] for t in T};B={}
    for i in range(0,len(s),16000):
        a=s[i:i+16000];f=ask('select t.sid,f.non_single_star from tap_upload.t as t left join gaiadr4.all_source_flags as f on f.source_id=t.sid',a);assert {int(r['sid']) for r in f}==set(a),'stars missing'
        for r in f: B[int(r['sid'])]=int(r['non_single_star'] or 0)&7                       # bit 3 (resolved pair) is not used
        time.sleep(1);b=ask(' union all '.join(f"select t.sid as sid,'{t}' as tab,x.solution_type as typ from tap_upload.t as t join gaiadr4.{t} as x on x.source_id=t.sid" for t in T),sorted(set(a)|{x for v in known.values() for x in v}))
        got={(r['tab'],int(r['sid'])) for r in b};assert all((t,x) in got for t in T for x in known[t]),'known members missing'
        for r in b:
            if int(r['sid']) in B: B[int(r['sid'])]|=kind(r['tab'],r['typ'])
        print(i+len(a),'of',len(s),'stars asked,',sum(v>0 for v in B.values()),'with a binary solution',flush=True);time.sleep(1)
    with open(out,'w') as h: h.write('source_id,binary\n');h.writelines(f'{k},{v}\n' for k,v in B.items() if v)
if __name__=='__main__': main(sys.argv[1])
