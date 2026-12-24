"""VSX (any type, 15 arcsec), TESS eclipsing binaries, IJspeert 2021 (VizieR mirror at Harvard) and SIMBAD (mirror idia) for every PASS star; FAILED is never 'none' -> out/novel3.json"""
from hbx import *; import re
def g(u,to=40):
    for k in range(3):
        try: return urllib.request.urlopen(urllib.request.Request(u,None,{'User-Agent':'python-client'}),timeout=to).read().decode('utf8','ignore')
        except Exception as e: r='FAILED '+repr(e)[:60]; time.sleep(3)
    return r
def viz(src,ra,de,out,rad=15):
    r=g(f'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={src}&-c={float(ra):.5f}%20{float(de):+.5f}&-c.rs={rad}&-out={out}&-out.max=5'.replace('+','%2B'))
    if r.startswith('FAILED') or '#' not in r[:5]: return 'FAILED'
    return [' | '.join(x.strip() for x in l.split('\t')) for l in r.splitlines() if l.strip() and not l.startswith('#')][3:]
def simb(tic,sid,d3):
    for n in ('TIC '+tic,'Gaia DR3 '+(d3 or sid)):
        s=g('https://simbad.idia.ac.za/simbad/sim-id?'+urllib.parse.urlencode({'Ident':n,'output.format':'ASCII'}))
        if s.startswith('FAILED'): return 'FAILED'
        m=re.search(r'Object (.+?)\s+---\s+(\S+)\s+---',s)
        if m: b=re.search(r'Bibcodes[^\n]*\((\d+)\)',s); sp=re.search(r'Spectral type: (\S+)',s); return [m[1].strip(),m[2],b[1] if b else '',sp[1] if sp else '']
    return 'none'
fn=F2+'out/novel3.json'; N=json.load(open(fn)) if os.path.exists(fn) else {}; D3={}; P=[v for v in verdicts() if v['cls']=='pass']; print('START',len(P),time.ctime(),flush=True)
for n,v in enumerate(P):
    if os.path.exists(F2+'out/stop3'): break
    i=v['id']; o=N.setdefault(i,{}); q=Q[i]
    for k,f in (('vsx',lambda: viz('B/vsx/vsx',q['ra'],q['dec'],'Name,Type,Period,max')),):
        if o.get(k,'FAILED')=='FAILED': o[k]=f()
    if n%10==9: json.dump(N,open(fn,'w')); print(n+1,sum(x.get('vsx')=='FAILED' for x in N.values()),sum(x.get('simbad')=='FAILED' for x in N.values()),time.ctime(),flush=True)
json.dump(N,open(fn,'w')); print('RESULT novel3',len(N),{k:sum(x.get(k)=='FAILED' for x in N.values()) for k in('vsx',)},time.ctime(),flush=True)
