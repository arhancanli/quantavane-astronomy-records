import json,urllib.request,time,sys,subprocess
def g(u):
    for k in range(4):
        try:
            r=urllib.request.Request(u,headers={'User-Agent':'python-client'})
            return json.loads(subprocess.run(["curl","-sL","-A","python-client","--max-time","60",u],capture_output=True).stdout)
        except Exception as e: err=e; time.sleep(3)
    raise err
c=json.load(open('data/catalogs.json'))
for r in json.load(open('data/runs.json'))['results']: print(r['name'],r['gps_start'],r['gps_end'],r['detectors'])
allv=[]
for x in c['results']:
    u=x['events_url'].split('?')[0]+'?format=json&include-default-parameters=true&pagesize=100'
    n=0
    while u:
        d=g(u); 
        for e in d['results']: e['catalog']=x['name'] if 'catalog' not in e else e['catalog']; allv.append(e); n+=1
        u=d.get('next'); time.sleep(.5)
    print(x['name'],n)
json.dump(allv,open('data/events_all.json','w'))
print(json.dumps(allv[0])[:1500])
