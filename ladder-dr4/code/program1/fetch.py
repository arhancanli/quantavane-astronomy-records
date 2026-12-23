"""DR3 and DR4 astrometry for a list of DR3 ids, by small uploads to the Gaia archive. usage: fetch.py list.csv outprefix batch ; resumable. Prints counts only (blinding)."""
import csv,sys,uuid,urllib.request,time,re,os
def upq(sql,ids,tries=6,to=110):
    vt='<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE><FIELD name="sid" datatype="long"/><DATA><TABLEDATA>'+''.join(f'<TR><TD>{x}</TD></TR>' for x in ids)+'</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>'
    b=uuid.uuid4().hex; F=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC='200000',QUERY=sql,UPLOAD='mytab,param:upf')
    body=''.join(f'--{b}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n' for k,v in F.items())+f'--{b}\r\nContent-Disposition: form-data; name="upf"; filename="t.vot"\r\nContent-Type: application/x-votable+xml\r\n\r\n{vt}\r\n--{b}--\r\n'
    err=''
    for k in range(tries):
        try: return urllib.request.urlopen(urllib.request.Request('https://gea.esac.esa.int/tap-server/tap/sync',body.encode(),{'Content-Type':f'multipart/form-data; boundary={b}','User-Agent':'python-client'}),timeout=to).read().decode()
        except urllib.error.HTTPError as e:
            t=e.read().decode('utf8','ignore'); err=f'HTTP {e.code} '+re.sub(r'\s+',' ',t)[-400:]
            if e.code==400: return 'ERR400 '+err
        except Exception as e: err=repr(e)[:100]
        time.sleep(8)
    return 'ERR '+err
C3='source_id,ra,dec,l,b,ecl_lat,parallax,parallax_error,phot_g_mean_mag,bp_rp,nu_eff_used_in_astrometry,pseudocolour,astrometric_params_solved,ruwe,astrometric_gof_al,phot_bp_rp_excess_factor'.split(',')
C4='source_id,ecl_lat,parallax,parallax_error,tentative_parallax_bias,phot_g_mean_mag,bp_rp,nu_eff_used_in_astrometry,pseudocolour,astrometric_params,ruwe,astrometric_gof_al,astrometric_excess_noise,unreliable_astrometry,astrometry_origin,ipd_frac_multi_peak,visibility_periods_used'.split(',')
S3='SELECT u.sid,'+','.join('g.'+c for c in C3)+' FROM tap_upload.mytab AS u JOIN gaiadr3.gaia_source AS g ON g.source_id=u.sid'
S4='SELECT u.sid,n.angular_distance,n.magnitude_difference,'+','.join('g.'+c for c in C4)+" FROM tap_upload.mytab AS u JOIN gaiadr4.dr3_neighbourhood AS n ON n.dr3_source_id=u.sid JOIN gaiadr4.gaia_source AS g ON g.source_id=n.source_id WHERE n.probable_match='true'"
if __name__=='__main__':
    ids=sorted({r['dr3_id'] for r in csv.DictReader(open(sys.argv[1]))},key=int); pre=sys.argv[2]; B=int(sys.argv[3]); lim=int(sys.argv[4]) if len(sys.argv)>4 and sys.argv[4].isdigit() else 10**9
    print('START',len(ids),time.strftime('%F %T'),flush=True); bad=0
    for tag,sql in ((('dr4',S4),('dr3',S3)) if 'dr4first' in sys.argv else (('dr3',S3),('dr4',S4))):
        for k in range(0,min(len(ids),lim*B),B):
            f=f'{pre}_{tag}_{k//B:03d}.csv'
            if os.path.exists(f): continue
            t=time.time(); s=upq(sql,ids[k:k+B])
            if s.startswith('ERR'):
                print(f,s[:300],flush=True); bad+=1
                if bad>6: sys.exit('RESULT stopped: too many errors')
                continue
            open(f,'w').write(s); print(os.path.basename(f),s.count('\n')-1,'of',len(ids[k:k+B]),'%.0f s'%(time.time()-t),flush=True); time.sleep(2)
    print('RESULT done',time.strftime('%F %T'),'errors',bad,flush=True)
