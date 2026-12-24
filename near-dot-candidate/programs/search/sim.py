import json,urllib.request,urllib.parse,time
def q(s,n=2000,t=170):
    u=urllib.request.Request('https://simbad.idia.ac.za/simbad/sim-tap/sync',urllib.parse.urlencode(dict(request='doQuery',lang='adql',format='json',maxrec=n,query=s)).encode(),headers={'User-Agent':'python-urllib'})
    return json.loads(urllib.request.urlopen(u,timeout=t).read())['data']
