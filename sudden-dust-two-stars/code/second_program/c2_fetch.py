"""check2: fetch. args: neo | img. One request at a time, resumable, byte count kept."""
import sys,os,json,csv,io,time,math,http.client,ssl,certifi,uuid,urllib.request,tarfile,gzip
S='scratch/c2b/'; L=json.load(open(S+'KEY_SEALED.json')); C=ssl.create_default_context(cafile=certifi.where())
def vot(rows): return '<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="t"><FIELD name="n" datatype="int"/><FIELD name="ra" datatype="double" unit="deg"/><FIELD name="dec" datatype="double" unit="deg"/><DATA><TABLEDATA>'+''.join(f'<TR><TD>{a}</TD><TD>{b:.7f}</TD><TD>{c:.7f}</TD></TR>' for a,b,c in rows)+'</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>'
def tap(q,rows,to=590):
    b=uuid.uuid4().hex; F=dict(QUERY=q,LANG='ADQL',REQUEST='doQuery',FORMAT='csv',UPLOAD='t,param:tt')
    body=''.join(f'--{b}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n' for k,v in F.items())+f'--{b}\r\nContent-Disposition: form-data; name="tt"; filename="t.xml"\r\nContent-Type: application/x-votable+xml\r\n\r\n{vot(rows)}\r\n--{b}--\r\n'
    c=http.client.HTTPSConnection('irsa.ipac.caltech.edu',timeout=to,context=C); c.request('POST','/TAP/sync',body=body.encode(),headers={'Content-Type':'multipart/form-data; boundary='+b,'User-Agent':'python-client'}); r=c.getresponse(); return r.status,r.read().decode('utf8','ignore')
if sys.argv[1]=='neo':
    U=[(i,float(r['ra']),float(r['dec'])) for i,r in enumerate(L) if r['kind']!='shuffled']; W="contains(point('ICRS',p.ra,p.dec),circle('ICRS',t.ra,t.dec,0.0034))=1"
    for tab,cols in (('allwise_p3as_mep','p.w1mpro_ep,p.w1sigmpro_ep,p.w1rchi2_ep,p.w2mpro_ep,p.w2sigmpro_ep,p.w2rchi2_ep,p.qi_fact,p.saa_sep,p.moon_masked,p.cc_flags'),('neowiser_p1bs_psd','p.w1mpro,p.w1sigmpro,p.w1rchi2,p.w2mpro,p.w2sigmpro,p.w2rchi2,p.qi_fact,p.saa_sep,p.moon_masked,p.cc_flags,p.qual_frame,p.nb,p.w1sat,p.w2sat')):
        for k in range(0,len(U),8):
            f=S+f'{tab}_{k:02d}.csv'
            if os.path.exists(f): continue
            for a in range(4):
                t0=time.time()
                try:
                    s,t=tap(f"select t.n,p.mjd,p.ra,p.dec,{cols} from {tab} p, TAP_UPLOAD.t t where {W}",U[k:k+8])
                    if s!=200 or not t.startswith('n,'): raise IOError(f'{s} {t[:300]}')
                    open(f,'w').write(t); print(tab,k,t.count('\n'),'%.0f s'%(time.time()-t0),flush=True); break
                except Exception as e: print('ERR',tab,k,repr(e)[:300],flush=True); time.sleep(20)
if sys.argv[1]=='img':
    os.makedirs(S+'im',exist_ok=True); n=0; t0=time.time()
    for r in L:
        if r['kind']=='shuffled': continue
        for v in ('allwise','neo1','neo2','neo3','neo4','neo5','neo6','neo7','neo11'):
            f=S+f"im/{r['id']}_{v}.tgz"
            if os.path.exists(f): continue
            for a in range(4):
                try:
                    d=urllib.request.urlopen(urllib.request.Request(f"https://unwise.me/cutout_fits?version={v}&ra={float(r['ra']):.6f}&dec={float(r['dec']):.6f}&size=90&bands=12&file_img_m=on&file_n_m=on",headers={'User-Agent':'python-client'}),timeout=90,context=C).read()
                    if len(d)<2000: raise IOError(str(d[:80]))
                    open(f,'wb').write(d); n+=len(d); break
                except Exception as e: print('ERR',r['id'],v,repr(e)[:120],flush=True); time.sleep(5)
        print(r['id'],'%.1f MB %.0f s'%(n/1e6,time.time()-t0),flush=True)
print('RESULT',sys.argv[1],'end',time.ctime(),flush=True)
