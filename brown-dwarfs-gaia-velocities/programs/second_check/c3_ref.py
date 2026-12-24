import urllib.request,urllib.parse
def tap(q):
    d=urllib.parse.urlencode(dict(request='doQuery',lang='adql',format='tsv',query=q)).encode(); return urllib.request.urlopen(urllib.request.Request('https://simbad.idia.ac.za/simbad/sim-tap/sync',d,{'User-Agent':'research-script'}),timeout=100).read().decode()
for n in ('Ross 1063','UCAC4 594-048567','UCAC4 359-206919','UCAC4 724-050376','V* V677 Tau','BD+29 2346'):
    try: print('##',n,tap(f"SELECT TOP 9 r.\"year\",r.bibcode,r.title FROM ident AS i JOIN has_ref AS h ON h.oidref=i.oidref JOIN ref AS r ON r.oidbib=h.oidbibref WHERE i.id='{n}' ORDER BY r.\"year\" DESC"))
    except Exception as e: print(n,repr(e)[:80])
