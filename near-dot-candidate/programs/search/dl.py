import urllib.request,urllib.parse,csv,io,time
def dl(sql,t=110):
    """anonymous, documented access of the Astro Data Lab (query service, csv)"""
    u='https://datalab.noirlab.edu/query/query?'+urllib.parse.urlencode(dict(sql=sql,ofmt='csv',out='None',**{'async':'False'}))
    r=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client','X-DL-AuthToken':'anonymous.0.0.anon_access','Content-Type':'text/ascii','X-DL-TimeoutRequest':str(t)}),timeout=t+5).read().decode(errors='ignore')
    return list(csv.DictReader(io.StringIO(r))) if ',' in r.split('\n')[0] or '\n' in r.strip() else r
