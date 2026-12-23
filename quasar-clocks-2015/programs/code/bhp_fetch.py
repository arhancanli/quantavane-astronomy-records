"""Fetch new data WITHOUT looking: Gaia ids (TAP upload), ZTF object list (IRSA TAP upload), then ZTF curves by object number. Prints only counts."""
import csv,json,os,sys,time,io,urllib.request,urllib.parse,uuid,numpy as np
def post(u,f,files,to=110,n=4):
    b=uuid.uuid4().hex; B=''.join('--%s\r\nContent-Disposition: form-data; name="%s"\r\n\r\n%s\r\n'%(b,k,v) for k,v in f.items())
    for k,(fn,c) in files.items(): B+='--%s\r\nContent-Disposition: form-data; name="%s"; filename="%s"\r\nContent-Type: application/x-votable+xml\r\n\r\n%s\r\n'%(b,k,fn,c)
    B+='--%s--\r\n'%b
    for t in range(n):
        try: return urllib.request.urlopen(urllib.request.Request(u,B.encode(),{'User-Agent':'python-client','Content-Type':'multipart/form-data; boundary='+b}),timeout=to).read().decode()
        except urllib.error.HTTPError as e: err='HTTP %d '%e.code+e.read().decode('utf8','ignore')[:400]; time.sleep(10)
        except Exception as e: err=repr(e)[:200]; time.sleep(10)
    raise SystemExit('FAIL '+u+' '+err)
def curl(u,args=(),to=110,n=4):
    import subprocess
    for t in range(n):
        r=subprocess.run(['curl','-s','-f','-m',str(to),'-A','python-client',*args,u],capture_output=True)
        if r.returncode==0 and r.stdout: return r.stdout.decode()
        err='curl code %d'%r.returncode; time.sleep(12)
    raise IOError('FAIL '+u[:120]+' '+err)
def pix12(ra,de):
    """HEALPix nested, level 12"""
    ns=4096; z=np.sin(np.radians(de)); tt=(ra%360)/90.; za=abs(z)
    if za<=2/3:
        a=ns*(.5+tt); b=ns*z*.75; jp=int(a-b); jm=int(a+b); ifp,ifm=jp//ns,jm//ns; face=(ifp&3)|4 if ifp==ifm else (ifp&3 if ifp<ifm else (ifm&3)+8); ix=jm&(ns-1); iy=ns-(jp&(ns-1))-1
    else:
        nt=min(3,int(tt)); tp=tt-nt; tm=ns*np.sqrt(3*(1-za)); jp=min(ns-1,int(tp*tm)); jm=min(ns-1,int((1-tp)*tm)); face,ix,iy=(nt,ns-jm-1,ns-jp-1) if z>=0 else (nt+8,jp,jm)
    p=0
    for i in range(12): p|=((ix>>i)&1)<<(2*i)|((iy>>i)&1)<<(2*i+1)
    return face*ns*ns+p
def vot(rows): return '<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="t"><FIELD name="tid" datatype="char" arraysize="*"/><FIELD name="tra" datatype="double" unit="deg"/><FIELD name="tdec" datatype="double" unit="deg"/><DATA><TABLEDATA>'+''.join('<TR><TD>%s</TD><TD>%.7f</TD><TD>%.7f</TD></TR>'%r for r in rows)+'</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>'
def targets():
    T=[(r['id'],float(r['ra']),float(r['dec'])) for r in csv.DictReader(open('data/cand_pos.csv')) if r['id'][0]=='G']
    J=json.load(open('data/controls_raw.json')); T+=[('Q%s_%d'%(k[4:],i),x['ra'],x['dec']) for k,v in J.items() for i,x in enumerate(v[:4])]
    for i,m in enumerate(json.load(open('data/miras_sel.json'))): T.append(('M%02d'%i,m['ra'],m['dec']))
    T.append(('PKS2131',323.5429596,-1.8881219)); return T
if __name__=='__main__':
    step=sys.argv[1]
    if step=='gaia':
        sys.path.insert(0,'tools'); from tapr import q
        T=targets(); out=[]
        for i in range(0,len(T),60):
            W=set()
            for t,ra,de in T[i:i+60]:
                for dx in(-3,0,3):
                    for dy in(-3,0,3): W.add(pix12(ra+dx/3600/np.cos(np.radians(de)),de+dy/3600))
            x=q('select source_id,ra,dec,phot_g_mean_mag,phot_g_n_obs from gaiadr4.gaia_source where '+' or '.join('source_id between %d and %d'%(p<<35,((p+1)<<35)-1) for p in sorted(W)),20000,6,100)
            if x[:3]=='ERR': print(x[:400]); sys.exit()
            r=[(d['source_id'],float(d['ra']),float(d['dec']),d['phot_g_mean_mag'],d['phot_g_n_obs']) for d in csv.DictReader(io.StringIO(x))]; m=0
            for t,ra,de in T[i:i+60]:
                for sid,a,b,g,n in r:
                    dd=np.hypot((a-ra)*np.cos(np.radians(de)),b-de)*3600
                    if dd<3.2: out.append(dict(tid=t,source_id=sid,phot_g_mean_mag=g,phot_g_n_obs=n,d=round(dd,3))); m+=1
            print('gaia',i,'rows',len(r),'matched',m,flush=True); time.sleep(3)
        w=csv.DictWriter(open('data/gaia_ids.csv','w'),out[0].keys()); w.writeheader(); w.writerows(out); print('RESULT gaia rows',len(out),'targets',len({r['tid'] for r in out}),'of',len(T))
    if step=='ztfobj':
        T=targets(); out=[]
        for i in range(0,len(T),100):
            open('data/up.xml','w').write(vot(T[i:i+100])); x=curl('https://irsa.ipac.caltech.edu/TAP/sync',('-F','REQUEST=doQuery','-F','LANG=ADQL','-F','FORMAT=csv','-F','UPLOAD=t,param:tb','-F','tb=@data/up.xml;type=application/x-votable+xml','-F','QUERY='+"select t.tid,z.oid,z.ra,z.dec,z.field,z.filtercode,z.ngoodobsrel,z.nobsrel from TAP_UPLOAD.t as t, ztf_objects_dr24 as z where contains(point('ICRS',z.ra,z.dec),circle('ICRS',t.tra,t.tdec,0.0005))=1"))
            r=list(csv.DictReader(io.StringIO(x))); out+=r; print('ztf',i,len(r),x[:200].replace('\n',' ') if not r else '',flush=True); time.sleep(4)
        w=csv.DictWriter(open('data/ztf_objs.csv','w'),out[0].keys()); w.writeheader(); w.writerows(out); print('RESULT ztf objects',len(out),'targets',len({r['tid'] for r in out}))
    if step=='ztflc':
        O=json.load(open('data/ztf_pick.json')); os.makedirs('data/ztf',exist_ok=True); n=0
        for k,oid in O:
            p=f'data/ztf/{oid}.csv'
            if os.path.exists(p): continue
            for t in range(4):
                try:
                    x=curl('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?ID=%s&BAD_CATFLAGS_MASK=32768&FORMAT=CSV'%oid,(),100,1)
                    L=x.split('\n'); h=L[0].split(','); ix=[h.index(c) for c in ('mjd','mag','magerr','filtercode')]; open(p,'w').write('\n'.join(','.join(l.split(',')[j] for j in ix) for l in L if l.count(',')>10)); n+=1; break
                except Exception as e: print(k,oid,repr(e)[:90],flush=True); time.sleep(15)
            time.sleep(0.7)
        print('RESULT ztf curves fetched now',n,'on disk',len(os.listdir('data/ztf')),'wanted',len(O))
