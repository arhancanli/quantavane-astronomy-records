"""ck2_tap.py OUT.csv 'SQL' : one synchronous anonymous ADQL query to ESA's Gaia archive (documented TAP service)"""
import sys,time,urllib.request,urllib.parse,urllib.error,re
def q(sql,out=None,maxrec=200000):
    u='https://gea.esac.esa.int/tap-server/tap/sync'
    d=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql,MAXREC=maxrec)).encode()
    for k in range(4):
        try:
            b=urllib.request.urlopen(urllib.request.Request(u,d,{'User-Agent':'python-client'}),timeout=55).read()
            if out: open(out,'wb').write(b)
            return b.decode()
        except urllib.error.HTTPError as e:
            t=re.sub(r'\s+',' ',e.read().decode(errors='ignore'))[-400:]
            if e.code not in(503,502,504): return 'ERR %d %s'%(e.code,t)
            print('busy',e.code); time.sleep(6)
        except Exception as e: print(repr(e)[:80]); time.sleep(5)
    return 'ERR gave up'
if __name__=='__main__':
    r=q(sys.argv[2],sys.argv[1] if sys.argv[1]!='-' else None); print(r[:3000] if sys.argv[1]=='-' else (r[:200],r.count('\n')))
