import urllib.request,urllib.parse,sys
# usage: wise_get.py COLUMNS OUT ; TAP of IRSA (program access documented there); one query
def q(sql,out):
    u='https://irsa.ipac.caltech.edu/TAP/sync?'+urllib.parse.urlencode(dict(QUERY=sql,FORMAT='CSV')); b=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client'}),timeout=110).read(); open(out,'wb').write(b); print(out,b.count(b'\n'),b[:160])
q(sys.argv[1],sys.argv[2])
