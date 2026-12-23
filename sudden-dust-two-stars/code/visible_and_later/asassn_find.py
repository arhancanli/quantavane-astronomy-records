import json,urllib.request,urllib.parse,time,csv
U='https://asassn-v3.ifa.hawaii.edu/v3/'; K=json.load(open('../c2b/KEY_SEALED.json'))
L=[('J195819',299.581639,37.852756),('J085453',133.721052,-41.442956)]+[(r['name']+'_'+r['id'],float(r['ra']),float(r['dec'])) for r in K if r['kind']=='quiet' and r['name'] in('q_J195819','q_J085453')]
def g(u):
    try: return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client','Accept':'*/*'}),timeout=60).read().decode()
    except urllib.error.HTTPError as e: return 'HTTP %d %s'%(e.code,e.read()[:300].decode())
    except Exception as e: return 'ERR '+repr(e)[:100]
M={}
for n,a,d in L:
    c=g(U+'stars/cone?'+urllib.parse.urlencode(dict(ra=a,dec=d,r=15))); time.sleep(1.2); print(n,c[:420 if n[0]=='J' else 160].replace('\n',' '),flush=True); M[n]=c
json.dump(M,open('asas/cone.json','w')); print('RESULT asas cone',time.ctime())
