import urllib.request,urllib.parse,json,time,re
def get(u): return json.load(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research-script'}),timeout=60))
T=lambda s: re.sub(r'<[^>]+>|\s+',' ',s or '')
for i in ('10.5281/zenodo.25421009','10.5281/zenodo.25417057'):
    a=get('https://api.datacite.org/dois/'+i)['data']['attributes']; d=T((a.get('descriptions') or [{}])[0].get('description')); print('##',i,a['titles'][0]['title'],'|',[c['name'] for c in a['creators']],a.get('version'),len(d))
    for w in ('31560','22907','2037','00278','91347','19518','218868','173818','92200'):
        for m in list(re.finditer(w,d))[:1]: print('  ',w,':',d[max(0,m.start()-260):m.end()+260])
    if i.endswith('1009'): print('  START',d[:900])
    time.sleep(1)
seen=set()
for p in (1,2):
    j=get('https://api.datacite.org/dois?'+urllib.parse.urlencode({'query':'creators.name:"Vander Galien"','page[size]':60,'page[number]':p,'sort':'-created'}))
    for d in j['data']:
        t=d['attributes']['titles'][0]['title']
        if re.search('gaia|radial|velocit|brown|orbit',t,re.I) and t not in seen: seen.add(t); print('VG',d['id'],d['attributes'].get('version'),d['attributes']['created'][:10],t[:150])
    time.sleep(1)
