"""journal papers with heartbeat star(s)/binaries in the title since 2025 (Crossref), and the known star names in their titles or abstracts"""
import json,urllib.request,urllib.parse,time,re
def get(u):
    for k in range(3):
        try: return json.loads(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python-client'}),timeout=60).read())
        except Exception as e: er=repr(e)[:80]; time.sleep(4)
    return dict(error=er)
S={}
for q in ('heartbeat star','heartbeat stars','heartbeat binary','heartbeat binaries','tidally excited oscillations eccentric binary','eccentric ellipsoidal variable periastron brightening'):
    r=get('https://api.crossref.org/works?'+urllib.parse.urlencode({'query.title':q,'rows':100,'filter':'from-pub-date:2024-01-01','select':'DOI,title,author,container-title,volume,page,article-number,issued,abstract'}))
    for m in r.get('message',{}).get('items',[]):
        t=re.sub(r'<[^>]+>|\s+',' ',(m.get('title') or [''])[0]); a=re.sub(r'<[^>]+>|\s+',' ',m.get('abstract') or '')
        if re.search(r'heartbeat (star|binar)|heartbeat system|tidally excited',t,re.I): S[m['DOI']]=(m['issued']['date-parts'],t.strip()[:140],(m.get('author') or [{}])[0].get('family'),(m.get('container-title') or ['?'])[0][:30],m.get('volume'),m.get('page') or m.get('article-number'),sorted(set(re.findall(r'(?:HD|HIP|TIC|KIC|V\d+|TYC|Gaia DR\d)\s?[\d-]+',t+' '+a)))[:12],a[:300])
    time.sleep(1)
for d,x in sorted(S.items(),key=lambda z:str(z[1][0]),reverse=True): print(d,*x[:7],'|',x[7] if '2026' in str(x[0]) else '')
print('RESULT',len(S))
