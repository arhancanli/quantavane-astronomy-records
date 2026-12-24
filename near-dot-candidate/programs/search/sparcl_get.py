"""public DESI DR1 / SDSS DR17 / BOSS spectra through NOIRLab SPARCL. usage: sparcl_get.py POS.csv LIST.json [noget]"""
import sys,csv,json,time,os,urllib.request,urllib.parse; sys.path.insert(0,'.')
import numpy as np
from dl import dl
A='https://astrosparcl.datalab.noirlab.edu/api'
def post(svc,params,body):
    u=f"{A}/{svc}/?"+urllib.parse.urlencode(params); return json.loads(urllib.request.urlopen(urllib.request.Request(u,json.dumps(body).encode(),{'Content-Type':'application/json','User-Agent':'python-client'}),timeout=110).read())
def find(P):
    R=[]
    for i in range(0,len(P),40):
        v=','.join("('%s',%.6f,%.6f)"%x for x in P[i:i+40]+[('ctl',144.6852,.9544)])
        for t in range(3):
            try: r=dl(f"select p.id,t.sparcl_id,t.data_release,t.redshift,t.spectype,t.specid,t.exptime,t.redshift_warning,t.wavemin,t.wavemax from sparcl.main as t,(values {v}) as p(id,pra,pdec) where q3c_join(p.pra,p.pdec,t.ra,t.dec,0.0006)"); break
            except Exception as e: r=None; print('ERR',repr(e)[:90]); time.sleep(4)
        if r is None: raise SystemExit('no answer')
        assert any(x['id']=='ctl' for x in r); R+=[x for x in r if x['id']!='ctl']
    return R
def get(R,out='sharp/sp'):
    os.makedirs(out,exist_ok=True); n=0
    for x in R:
        f=f"{out}/{x['id']}_{x['data_release']}_{x['specid']}.npz"
        if os.path.exists(f): n+=1; continue
        try:
            d=post('spectras',dict(include='sparcl_id,specid,flux,ivar,wavelength,redshift',format='json'),[x['sparcl_id']]); r=d[1] if isinstance(d,list) and len(d)>1 else d; np.savez_compressed(f,w=np.array(r['wavelength'],float),f=np.array(r['flux'],float),iv=np.array(r['ivar'],float),z=float(x['redshift'])); n+=1
        except Exception as e: print('ERR',x['id'],repr(e)[:160],str(d)[:200] if 'd' in dir() else '')
        time.sleep(.6)
    return n
if __name__=='__main__':
    P=[(r['id'],float(r['ra']),float(r['dec'])) for r in csv.DictReader(open(sys.argv[1]))]; R=find(P); json.dump(R,open(sys.argv[2],'w')); print('spectra listed',len(R),'objects',len({x['id'] for x in R}),'of',len(P))
    if len(sys.argv)<4: print('RESULT saved',get(R),'of',len(R))
