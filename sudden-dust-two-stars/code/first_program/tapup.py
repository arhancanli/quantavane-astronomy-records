"""NEOWISE single exposures from IRSA TAP with an uploaded list (documented interface); usage tapup.test n"""
import http.client,ssl,certifi,uuid,sys,time,csv,io
C=ssl.create_default_context(cafile=certifi.where())
def vot(rows):
    return ('<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="t"><FIELD name="n" datatype="int"/><FIELD name="ra" datatype="double" unit="deg"/><FIELD name="dec" datatype="double" unit="deg"/><DATA><TABLEDATA>'+''.join(f'<TR><TD>{a}</TD><TD>{b:.7f}</TD><TD>{c:.7f}</TD></TR>' for a,b,c in rows)+'</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>')
def tap(q,rows,to=300):
    b=uuid.uuid4().hex; F=dict(QUERY=q,LANG='ADQL',REQUEST='doQuery',FORMAT='csv',UPLOAD='t,param:tt')
    body=''.join(f'--{b}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n' for k,v in F.items())+f'--{b}\r\nContent-Disposition: form-data; name="tt"; filename="t.xml"\r\nContent-Type: application/x-votable+xml\r\n\r\n{vot(rows)}\r\n--{b}--\r\n'
    c=http.client.HTTPSConnection('irsa.ipac.caltech.edu',timeout=to,context=C); c.request('POST','/TAP/sync',body=body.encode(),headers={'Content-Type':'multipart/form-data; boundary='+b,'User-Agent':'python-client'}); r=c.getresponse(); return r.status,r.read().decode('utf8','ignore')
Q="select t.n,p.mjd,p.ra,p.dec,p.w1mpro,p.w1sigmpro,p.w2mpro,p.w2sigmpro,p.w1rchi2,p.w2rchi2,p.nb,p.na,p.cc_flags,p.qual_frame,p.w1mpro_allwise,p.w2mpro_allwise from neowiser_p1bs_psd p, TAP_UPLOAD.t t where contains(point('ICRS',p.ra,p.dec),circle('ICRS',t.ra,t.dec,0.0008))=1"
if __name__=='__main__':
    T=list(csv.DictReader(open('collisions/data/targets.csv'))); n=int(sys.argv[1]); R=[(i,float(r['ra']),float(r['dec'])) for i,r in enumerate(T)]; R=(R[-8:]+R[:n])[:n]
    t0=time.time(); s,t=tap(Q,R,85); print(s,len(t),round(time.time()-t0,1)); print(t[:600])
