import urllib.request,urllib.parse,json,time,csv
def dc(q,n=8,sort='-created'):
    u='https://api.datacite.org/dois?'+urllib.parse.urlencode({'query':q,'page[size]':n,'sort':sort})
    try: j=json.load(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research-script'}),timeout=60))
    except Exception as e: return -1,[repr(e)[:60]]
    return j['meta']['total'],[(d['id'],d['attributes'].get('version') or '',(d['attributes'].get('created') or '')[:10],((d['attributes'].get('titles') or [{}])[0].get('title') or '')[:110]) for d in j['data']]
def show(l,q,n=8):
    a,b=dc(q,n); print(l,a); [print('   ',*x) if isinstance(x,tuple) else print('   ',x) for x in b]; time.sleep(1.2)
show('control','"BD+29 2346" OR "TYC 1995-01867-1"',2)
show('VG','creators.name:"Vander Galien"',12)
show('HIP 22907','"HIP 22907" OR "HD 31560" OR "GJ 2037" OR "BDASOI-00278" OR "4879850208590379904"',4)
show('HD','"HD 91347" OR "HD 19518" OR "HD 218868" OR "HD 173818" OR "HIP 92200"',5)
show('ids','"834923367257321856" OR "31251045334952960" OR "1935133906477014016" OR "4258375617747092864"',4)
show('Ross 1063','"Ross 1063" OR "ASOI-00054" OR "2052469973468984192"',4)
show('ASOI','"ASOI-07920" OR "ASOI-02359" OR "2391031078485526784" OR "1463873121044222848"',4)
show('KOI','"KOI-7151" OR "ASOI-03026" OR "2107203009456314496"',4)
show('red','"LP 387-32" OR "G 100-32" OR "LSPM J0553+1742" OR "LP 415-162"',4)
show('topic','titles.title:(Gaia AND DR4) AND (APOGEE OR "radial velocity" OR "radial velocities") AND ("brown dwarf" OR "brown dwarfs") AND created:[2026-12-05 TO 2026-12-31]',14)
show('topic2','(BDASOI OR "brown dwarf candidates") AND "Gaia DR4" AND created:[2026-12-10 TO 2026-12-31]',14)
