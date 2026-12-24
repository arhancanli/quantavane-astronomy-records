import urllib.request,urllib.parse,sys,time,re
def q(sql,n=2000,tries=8,to=90):
    d=urllib.parse.urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=sql,MAXREC=n)).encode()
    for k in range(tries):
        try: return urllib.request.urlopen(urllib.request.Request("https://gea.esac.esa.int/tap-server/tap/sync",d,{"User-Agent":"python-client"}),timeout=to).read().decode()
        except urllib.error.HTTPError as e:
            t=e.read().decode("utf8","ignore")
            if e.code==400: return "ERR400 "+re.sub(r"\s+"," ",t)[-900:]
            err=f"HTTP {e.code}"
        except Exception as e: err=repr(e)[:80]
        time.sleep(7)
    return "ERR "+err
if __name__=="__main__": print(q(sys.argv[1]))
